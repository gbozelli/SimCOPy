"""Modulador de Mach-Zehnder (MZM) e modulador em quadratura."""
from __future__ import annotations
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
    """
    t_i = mzm_field(1.0, *push_pull(v_i, v_bias), vpi, a1, a2)
    t_q = mzm_field(1.0, *push_pull(v_q, v_bias), vpi, a1, a2)
    return 0.5 * field * (t_i + q_gain * np.exp(1j * quadrature_phase) * t_q)

def arcsin_predistortion(signal, vpi, depth):
    """Tensão por braço que deixa o campo de um MZM em push-pull no nulo igual a depth·signal.
    `signal` em [−1, 1], 0 < depth <= 1.
    """
    return vpi / np.pi * np.arcsin(depth * np.asarray(signal))
