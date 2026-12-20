"""Modulador de Mach-Zehnder (MZM) e modulador em quadratura."""
from __future__ import annotations
import cmath
import math
import numba
import numpy as np

def mzm_field(field, v1, v2, vpi, a1=0.5, a2=0.5):
    """Campo na saída do MZM com tensões v1, v2 [V] nos braços e amplitudes a1, a2."""
    return field * (a1 * np.exp(1j * np.pi * v1 / vpi) + a2 * np.exp(1j * np.pi * v2 / vpi))

def push_pull(v, v_bias):
    """Tensões dos braços em push-pull com polarização simétrica: (v − V_b/2, −v + V_b/2)."""
    return v - 0.5 * v_bias, -v + 0.5 * v_bias

def iq_field(field, v_i, v_q, vpi, v_bias, quadrature_phase, a1=0.5, a2=0.5, q_gain=1.0):
    """Modulador em quadratura: (1/2)·[t(v_i) + q_gain·exp(i·θ)·t(v_q)]·campo, com t o MZM em
    push-pull de cada braço e θ = `quadrature_phase` [rad].

    Em push-pull, os braços têm fases opostas, ±φ, e t = a1·exp(iφ) + a2·exp(−iφ) =
    (a1 + a2)·cos φ + i·(a1 − a2)·sen φ. A conta é feita amostra a amostra num laço compilado
    pelo Numba, sem os vetores intermediários do numpy; o resultado difere do numpy só no
    arredondamento (~10⁻¹⁶).
    """
    field, v_i, v_q = np.broadcast_arrays(np.asarray(field, dtype=complex),
                                          np.asarray(v_i, dtype=float),
                                          np.asarray(v_q, dtype=float))
    out = _iq_loop(np.ascontiguousarray(field).ravel(), np.ascontiguousarray(v_i).ravel(),
                   np.ascontiguousarray(v_q).ravel(), float(vpi), 0.5 * float(v_bias),
                   complex(q_gain * cmath.exp(1j * quadrature_phase)), float(a1 + a2),
                   float(a1 - a2)).reshape(field.shape)
    return out[()] if out.ndim == 0 else out

@numba.njit(cache=True, nogil=True)
def _iq_loop(field, v_i, v_q, vpi, half_bias, rotation, a_sum, a_diff):
    out = np.empty(field.shape[0], dtype=np.complex128)
    for n in range(field.shape[0]):
        phi_i = math.pi * (v_i[n] - half_bias) / vpi
        phi_q = math.pi * (v_q[n] - half_bias) / vpi
        t_i = complex(a_sum * math.cos(phi_i), a_diff * math.sin(phi_i))
        t_q = complex(a_sum * math.cos(phi_q), a_diff * math.sin(phi_q))
        out[n] = 0.5 * field[n] * (t_i + rotation * t_q)
    return out

def arcsin_predistortion(signal, vpi, depth):
    """Tensão por braço que deixa o campo de um MZM em push-pull no nulo igual a depth·signal.
    `signal` em [−1, 1], 0 < depth <= 1.
    """
    return vpi / np.pi * np.arcsin(depth * np.asarray(signal))
