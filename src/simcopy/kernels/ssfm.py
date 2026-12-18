"""Split-step de Fourier simétrico, escalar e vetorial."""

from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from . import birefringence as bir

MANAKOV_FACTOR = 8.0 / 9.0

# Os passos são arredondados para baixo numa escala geométrica, max_step / STEP_RATIO^k, para que
# passos seguidos se repitam e o operador linear de um passo possa ser reaproveitado.
STEP_RATIO = 2.0 ** (1 / 8)

@dataclass(frozen=True)
class FiberKernelParams:
    length: float
    beta2: float
    gamma: float
    alpha_np: float
    pmd_coefficient: float = 0.0
    correlation_length: float = 50.0
    manakov: bool = True
    beta3: float = 0.0                # s^3/m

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

def propagate(field, omega, p: FiberKernelParams, rng=None,
              max_step=5e3, max_phase_deg=0.5, min_step=1.0, positions=None):
    """
    field: envoltória A(z, t) do Agrawal, (n_pol, N), em √W.
    Devolve um campo ou uma lista de campos após a propagação.

    Cada passo é meio passo linear, a parte não linear no meio e outro meio passo linear. O
    segundo meio passo de um passo é aplicado junto com o primeiro do seguinte, na mesma ida à
    frequência; a rotação da PMD, que não depende da frequência, fica entre os dois.

    O passo é o maior que gira no máximo max_phase_deg no pico de potência, arredondado para
    baixo pela escala de STEP_RATIO. O pico é o do campo no meio do passo anterior, corrigido
    pela atenuação do meio passo que falta.

    positions: distâncias em ordem crescente, de 0 a p.length
    O passo é encurtado para cair em cada posição, então a sequencia de passos 
    (e o sorteio da PMD) nao e a mesma de uma chamada sem `positions`.
    """
    field = np.array(field, dtype=complex, copy=True)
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
            dtau = bir.dgd_for_step(p.pmd_coefficient, dz, p.correlation_length) if vec else 0.0
            if dtau != 0.0:
                ph = np.exp(-0.5j * omega * dtau)
                first = np.vstack([half * ph, half * np.conj(ph)])
            operators[dz] = (half, first)
        return operators[dz]

    def finish(spectrum, rest):
        """Aplica o meio passo linear e a rotação que faltam do passo anterior."""
        if rest is None:
            return spectrum
        half, rotation = rest
        spectrum = spectrum * half
        if rotation is not None:
            spectrum = np.vstack(bir.apply_rotation(spectrum[0], spectrum[1], rotation))
        return spectrum

    u = field
    rest = None                      # o que falta aplicar em u para ter o campo em z
    rest_loss = 1.0                  # atenuação de potência desse meio passo
    z = 0.0
    while z < p.length - 1e-9:
        pmax = float(np.max(np.sum(np.abs(u)**2, axis=0))) * rest_loss * nl_factor * p.gamma
        dz = max_step if pmax <= 0 else quantized_step(max_phase / pmax, max_step)
        # O último passo nunca pode ultrapassar o fim da fibra
        dz = min(max(dz, min_step), p.length - z)
        if pending:
            dz = min(dz, pending[0] - z)

        half, first = step_operators(dz)
        u = np.fft.ifft(finish(np.fft.fft(u, axis=-1), rest) * first, axis=-1)

        # Comprimento efetivo do passo.
        # A intensidade aqui é a do ponto médio.
        # Sem isso, passos podem errar a fase não linear.
        dz_nl = dz if p.alpha_np == 0 else 2.0 * np.sinh(p.alpha_np * dz / 2) / p.alpha_np
        u = u * np.exp(1j * p.gamma * nl_factor * np.sum(np.abs(u)**2, axis=0) * dz_nl)

        rotation = None
        if pmd and bir.sections_crossed(z, z + dz, p.correlation_length) > 0:
            rotation = bir.random_su2(rng)
        rest, rest_loss = (half, rotation), np.exp(-p.alpha_np * dz / 2)
        z += dz
        if z >= p.length - 1e-9 or (pending and z >= pending[0] - 1e-9):
            u = np.fft.ifft(finish(np.fft.fft(u, axis=-1), rest), axis=-1)
            rest, rest_loss = None, 1.0
        while pending and z >= pending[0] - 1e-9:
            snapshots.append(u.copy())
            pending.pop(0)
    return (u, snapshots) if positions is not None else u
