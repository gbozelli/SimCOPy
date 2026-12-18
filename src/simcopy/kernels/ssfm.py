"""Split-step de Fourier simetrico, escalar e vetorial."""

from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from . import birefringence as bir

MANAKOV_FACTOR = 8.0 / 9.0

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

def _linear_half(Ax, Ay, omega, beta2, alpha_np, dz, dtau=0.0, beta3=0.0):
    phase = 0.5j * beta2 * omega**2
    if beta3 != 0.0:
        # Convenção do projeto: o termo cúbico troca de sinal por conta da portadora
        phase = phase - (1j / 6.0) * beta3 * omega**3
    op = np.exp((-0.5 * alpha_np + phase) * (dz / 2.0))
    Ax_f = np.fft.fft(Ax) * op
    if Ay is None:
        return np.fft.ifft(Ax_f), None
    Ay_f = np.fft.fft(Ay) * op
    Ax_f, Ay_f = bir.apply_dgd_freq(Ax_f, Ay_f, omega, dtau)
    return np.fft.ifft(Ax_f), np.fft.ifft(Ay_f)

def propagate(field, omega, p: FiberKernelParams, rng=None,
              max_step=5e3, max_phase_deg=0.5, min_step=1.0, positions=None):
    """
    field: envoltória A(z, t) do Agrawal, (n_pol, N), em √W.
    Devolve um campo ou uma lista de campos após a propagação.

    positions: distâncias em ordem crescente, de 0 a p.length
    O passo é encurtado para cair em cada posição, então a sequencia de passos 
    (e o sorteio da PMD) nao e a mesma de uma chamada sem `positions`.
    """
    field = np.array(field, dtype=complex, copy=True)
    vec = field.shape[0] == 2
    Ax = field[0]
    Ay = field[1] if vec else None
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
    z = 0.0
    while z < p.length - 1e-9:
        inten = np.abs(Ax)**2 + (np.abs(Ay)**2 if vec else 0.0)
        pmax = float(np.max(inten)) * nl_factor * p.gamma
        dz = max_step if pmax <= 0 else min(max_step, max_phase / pmax)
        # O último passo nunca pode ultrapassar o fim da fibra
        dz = min(max(dz, min_step), p.length - z)
        if pending:
            dz = min(dz, pending[0] - z)

        dtau = bir.dgd_for_step(p.pmd_coefficient, dz, p.correlation_length) if vec else 0.0
        Ax, Ay = _linear_half(Ax, Ay, omega, p.beta2, p.alpha_np, dz, dtau, p.beta3)

        # Comprimento efetivo do passo.
        # A intensidade aqui é a do ponto médio.
        # Sem isso, passos podem errar a fase não linear.
        dz_nl = dz if p.alpha_np == 0 else 2.0 * np.sinh(p.alpha_np * dz / 2) / p.alpha_np
        inten = np.abs(Ax)**2 + (np.abs(Ay)**2 if vec else 0.0)
        nl = np.exp(1j * p.gamma * nl_factor * inten * dz_nl)
        Ax = Ax * nl
        if vec:
            Ay = Ay * nl

        Ax, Ay = _linear_half(Ax, Ay, omega, p.beta2, p.alpha_np, dz, 0.0, p.beta3)

        if vec and rng is not None and p.pmd_coefficient > 0:
            if bir.sections_crossed(z, z + dz, p.correlation_length) > 0:
                Ax, Ay = bir.apply_rotation(Ax, Ay, bir.random_su2(rng))
        z += dz
        while pending and z >= pending[0] - 1e-9:
            snapshots.append(np.vstack([Ax, Ay]) if vec else Ax[None, :].copy())
            pending.pop(0)
    out = np.vstack([Ax, Ay]) if vec else Ax[None, :]
    return (out, snapshots) if positions is not None else out
