"""Split-step de Fourier simétrico, escalar e vetorial."""

from __future__ import annotations
from dataclasses import dataclass
import numpy as np
import scipy.fft
from ....core.device import array_module, to_host
from . import birefringence as bir

MANAKOV_FACTOR = 8.0 / 9.0

# Os passos são arredondados para baixo numa escala geométrica, max_step / STEP_RATIO^k, para que
# passos seguidos se repitam e o operador linear de um passo possa ser reaproveitado.
STEP_RATIO = 2.0 ** (1 / 8)

# Método do erro local: fator de mudança do passo e fase não linear do primeiro passo
LOCAL_ERROR_GROWTH = 2.0 ** (1 / 3)
LOCAL_ERROR_FIRST_PHASE_DEG = 0.5

# Passo mínimo [m]: o critério da fase não deixa o passo cair abaixo disso
MIN_STEP = 1.0

# Precisão do campo dentro da fibra. Em precisão simples, a FFT é a do scipy, que tem as
# transformadas em complex64 (a do numpy calcula em dupla e devolve em simples, sem ganho).
PRECISION = {"double": (np.complex128, np.fft), "single": (np.complex64, scipy.fft)}

def _precision(precision: str):
    if precision not in PRECISION:
        raise ValueError(f"precision = {precision!r}; use {sorted(PRECISION)}")
    return PRECISION[precision]

@dataclass(frozen=True)
class FiberKernelParams:
    length: float
    beta2: float
    gamma: float
    alpha_np: float
    pmd_coefficient: float = 0.0              # 0 = sem PMD (neutro)
    correlation_length: float | None = None   # m, obrigatório com PMD
    manakov: bool = True
    beta3: float = 0.0                # s^3/m (0 = neutro)

    def __post_init__(self):
        if self.pmd_coefficient > 0 and self.correlation_length is None:
            raise ValueError("com PMD (pmd_coefficient > 0), informe correlation_length")

def linear_operator(omega, p: FiberKernelParams, dz: float) -> np.ndarray:
    """Parte linear (atenuação e dispersão) de um trecho dz, na frequência."""
    phase = 0.5j * p.beta2 * omega**2
    if p.beta3 != 0.0:
        # Convenção do projeto: o termo cúbico troca de sinal por conta da portadora
        phase = phase - (1j / 6.0) * p.beta3 * omega**3
    return np.exp((-0.5 * p.alpha_np + phase) * dz)

def quantized_step(dz: float, max_step: float) -> float:
    """Maior passo da forma max_step / STEP_RATIO^k que não passa de dz."""
    if dz >= max_step:
        return max_step
    k = np.ceil(np.log(max_step / dz) / np.log(STEP_RATIO) - 1e-9)
    return max_step / STEP_RATIO**k

def propagate(field, omega, p: FiberKernelParams, rng=None, *, max_step: float,
              max_phase_deg: float, min_step: float = MIN_STEP, positions=None,
              local_error: float | None = None, precision: str = "double",
              device: str = "cpu"):
    """
    field: envoltória A(z, t) do Agrawal, (n_pol, N), em √W.
    Devolve um campo ou uma lista de campos após a propagação.

    Cada passo é meio passo linear, a parte não linear no meio e outro meio passo linear. O
    segundo meio passo de um passo é aplicado junto com o primeiro do seguinte, na mesma ida à
    frequência; a rotação da PMD, que não depende da frequência, fica entre os dois.

    O passo é o maior que gira no máximo max_phase_deg no pico de potência, arredondado para
    baixo pela escala de STEP_RATIO. O pico é o do campo no meio do passo anterior, corrigido
    pela atenuação do meio passo que falta.

    local_error: com um valor, o passo sai do método do erro local [Sinkin et al., 2003], com essa
    tolerância, e max_phase_deg não é usado (ver `_propagate_local_error`).

    positions: distâncias em ordem crescente, de 0 a p.length
    O passo é encurtado para cair em cada posição, então a sequencia de passos 
    (e o sorteio da PMD) nao e a mesma de uma chamada sem `positions`.

    precision: "double" (complex128) ou "single" (complex64). O campo devolvido fica nessa
    precisão. O passo sai da potência de pico, que muda um pouco com a precisão; quando ela cai
    perto da fronteira entre dois passos, a sequência de passos muda, e com PMD o sorteio também.
    É outra realização da PMD, com a mesma estatística.

    device: "cpu" (numpy) ou "gpu" (CuPy, ver 'core/device.py'). Na GPU, o campo e os operadores
    ficam na memória da placa durante a fibra, e o resultado volta para o processador. O sorteio
    da PMD continua no processador, com o mesmo gerador.
    """
    dtype, fft = _precision(precision)
    xp = array_module(device)
    if xp is not np:
        fft, omega = xp.fft, xp.asarray(omega)
    field = xp.array(field, dtype=dtype, copy=True)
    vec = field.shape[0] == 2
    pending, snapshots = [], []
    if positions is not None:
        pending = [float(v) for v in positions]
        if any(b < a for a, b in zip(pending, pending[1:])) or \
                (pending and (pending[0] < 0.0 or pending[-1] > p.length + 1e-9)):
            raise ValueError("positions: use distancias crescentes entre 0 e o comprimento da fibra")
        while pending and pending[0] <= 1e-9:          # posição 0 é o campo de entrada
            snapshots.append(field.copy())
            pending.pop(0)
    if local_error is not None:
        if local_error <= 0:
            raise ValueError("local_error: a tolerancia do erro local tem de ser positiva")
        u = _propagate_local_error(field, omega, p, rng, max_step, min_step, local_error,
                                   pending, snapshots, dtype, fft, xp)
        return _done(u, snapshots, positions)
    nl_factor = MANAKOV_FACTOR if p.manakov else 1.0
    max_phase = np.deg2rad(max_phase_deg)
    pmd = vec and rng is not None and p.pmd_coefficient > 0

    operators: dict[float, tuple[np.ndarray, np.ndarray]] = {}
    def step_operators(dz):
        """Meio passo linear sem DGD e meio passo com o DGD do passo inteiro."""
        if dz not in operators:
            if len(operators) >= 2:
                operators.pop(next(iter(operators)))
            half = linear_operator(omega, p, dz / 2.0)
            first = half[None, :]
            dtau = (bir.dgd_for_step(p.pmd_coefficient, dz, p.correlation_length)
                    if vec and p.pmd_coefficient > 0 else 0.0)
            if dtau != 0.0:
                ph = xp.exp(-0.5j * omega * dtau)
                first = xp.vstack([half * ph, half * xp.conj(ph)])
            operators[dz] = (half.astype(dtype), first.astype(dtype))
        return operators[dz]

    def finish(spectrum, rest):
        """Aplica o meio passo linear e a rotação que faltam do passo anterior."""
        if rest is None:
            return spectrum
        half, rotation = rest
        spectrum = spectrum * half
        if rotation is not None:
            spectrum = xp.vstack(bir.apply_rotation(spectrum[0], spectrum[1], rotation))
        return spectrum

    u = field
    rest = None                      # o que falta aplicar em u para ter o campo em z
    rest_loss = 1.0                  # atenuação de potência desse meio passo
    z = 0.0
    while z < p.length - 1e-9:
        pmax = float(xp.max(xp.sum(xp.abs(u)**2, axis=0))) * rest_loss * nl_factor * p.gamma
        dz = max_step if pmax <= 0 else quantized_step(max_phase / pmax, max_step)
        # O último passo nunca pode ultrapassar o fim da fibra
        dz = min(max(dz, min_step), p.length - z)
        if pending:
            dz = min(dz, pending[0] - z)

        half, first = step_operators(dz)
        u = fft.ifft(finish(fft.fft(u, axis=-1), rest) * first, axis=-1)

        # Comprimento efetivo do passo.
        # A intensidade aqui é a do ponto médio.
        # Sem isso, passos podem errar a fase não linear.
        dz_nl = dz if p.alpha_np == 0 else 2.0 * np.sinh(p.alpha_np * dz / 2) / p.alpha_np
        # dz_nl como float do python, para não levar o campo de volta à precisão dupla
        u = u * xp.exp(1j * p.gamma * nl_factor * xp.sum(xp.abs(u)**2, axis=0) * float(dz_nl))

        rotation = None
        if pmd and bir.sections_crossed(z, z + dz, p.correlation_length) > 0:
            rotation = xp.asarray(bir.random_su2(rng).astype(dtype))
        rest, rest_loss = (half, rotation), np.exp(-p.alpha_np * dz / 2)
        z += dz
        if z >= p.length - 1e-9 or (pending and z >= pending[0] - 1e-9):
            u = fft.ifft(finish(fft.fft(u, axis=-1), rest), axis=-1)
            rest, rest_loss = None, 1.0
        while pending and z >= pending[0] - 1e-9:
            snapshots.append(u.copy())
            pending.pop(0)
    return _done(u, snapshots, positions)

def _done(u, snapshots, positions):
    """O campo (e as posições pedidas) de volta na memória do processador."""
    u = to_host(u)
    return (u, [to_host(s) for s in snapshots]) if positions is not None else u

def _propagate_local_error(field, omega, p: FiberKernelParams, rng, max_step, min_step,
                           tolerance, pending, snapshots, dtype=np.complex128, fft=np.fft,
                           xp=np):
    """
    SSFM com o passo do método do erro local [Sinkin et al., 2003]. De z, um passo grosso de 2h e
    dois finos de h chegam a z + 2h; δ = ‖u_f − u_g‖/‖u_f‖ é comparado com a tolerância δ_G:
    - δ > 2·δ_G: descarta e refaz com h/2,
    - δ_G < δ ≤ 2·δ_G: aceita e divide o próximo h por 2^(1/3),
    - δ < δ_G/2: aceita e multiplica o próximo h por 2^(1/3),
    - senão, aceita e mantém h.
    O campo aceito é (4/3)·u_f − (1/3)·u_g, que cancela o termo principal do erro.

    PMD: o DGD do trecho de 2h é aplicado uma vez, no começo, igual nos dois caminhos, para não
    entrar na diferença entre eles; a rotação vem depois de aceito o trecho. Um trecho descartado
    não sorteia nada.
    """
    vec = field.shape[0] == 2
    nl_factor = MANAKOV_FACTOR if p.manakov else 1.0
    pmd = vec and rng is not None and p.pmd_coefficient > 0
    operators: dict[float, np.ndarray] = {}

    def linear(dz):
        if dz not in operators:
            if len(operators) >= 6:
                operators.pop(next(iter(operators)))
            operators[dz] = linear_operator(omega, p, dz).astype(dtype)
        return operators[dz]

    def nonlinear(a, dz):
        dz_nl = dz if p.alpha_np == 0 else 2.0 * np.sinh(p.alpha_np * dz / 2) / p.alpha_np
        return a * xp.exp(1j * p.gamma * nl_factor * xp.sum(xp.abs(a)**2, axis=0) * float(dz_nl))

    def steps(spectrum, sizes):
        """Passos simétricos seguidos, com os meios passos lineares do meio juntos."""
        a = spectrum * linear(sizes[0] / 2)
        for i, dz in enumerate(sizes):
            a = fft.fft(nonlinear(fft.ifft(a, axis=-1), dz), axis=-1)
            rest = dz / 2 + (sizes[i + 1] / 2 if i + 1 < len(sizes) else 0.0)
            a = a * linear(rest)
        return a

    spectrum = fft.fft(field, axis=-1)
    pmax = float(xp.max(xp.sum(xp.abs(field)**2, axis=0))) * nl_factor * p.gamma
    first = np.deg2rad(LOCAL_ERROR_FIRST_PHASE_DEG) / pmax if pmax > 0 else max_step
    h = quantized_step(first / 2, max_step / 2)
    z = 0.0
    while z < p.length - 1e-9:
        h = min(max(h, min_step / 2), max_step / 2)
        end = pending[0] if pending else p.length
        hh = min(h, (end - z) / 2)
        start = spectrum
        dtau = (bir.dgd_for_step(p.pmd_coefficient, 2 * hh, p.correlation_length)
                if vec and p.pmd_coefficient > 0 else 0.0)
        if dtau != 0.0:
            ph = xp.exp(-0.5j * omega * dtau)
            start = spectrum * xp.vstack([ph, xp.conj(ph)]).astype(dtype)
        coarse = steps(start, [2 * hh])
        fine = steps(start, [hh, hh])
        norm = float(xp.linalg.norm(fine))
        delta = float(xp.linalg.norm(fine - coarse)) / max(norm, 1e-300)
        if delta > 2 * tolerance and hh > min_step / 2:
            h = hh / 2
            continue
        spectrum = (4 * fine - coarse) / 3
        if pmd and bir.sections_crossed(z, z + 2 * hh, p.correlation_length) > 0:
            rotation = xp.asarray(bir.random_su2(rng).astype(dtype))
            spectrum = xp.vstack(bir.apply_rotation(spectrum[0], spectrum[1], rotation))
        z += 2 * hh
        if hh == h:                  # um trecho encurtado pelo fim não muda o passo
            if delta > tolerance:
                h = hh / LOCAL_ERROR_GROWTH
            elif delta < tolerance / 2:
                h = hh * LOCAL_ERROR_GROWTH
        if pending and z >= pending[0] - 1e-9:
            u = fft.ifft(spectrum, axis=-1)
            while pending and z >= pending[0] - 1e-9:
                snapshots.append(u.copy())
                pending.pop(0)
    return fft.ifft(spectrum, axis=-1)
