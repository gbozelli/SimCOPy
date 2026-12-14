"""Fotodetector p-i-n: detecção quadrática e ruído."""
from __future__ import annotations
import numpy as np
from ..core.units import Q_ELECTRON, K_BOLTZMANN
from .filters import lowpass_response, noise_bandwidth, apply_response  # noqa: F401

def photocurrent(field, responsivity, dark_current=0.0):
    """Corrente R·(|A_x|² + |A_y|²) + I_d [A] de um campo (n_pol, N)."""
    return responsivity * np.sum(np.abs(np.asarray(field)) ** 2, axis=0) + dark_current

def thermal_density(temperature, load_resistance, noise_figure=1.0):
    """Densidade unilateral do ruído térmico, sqrt(4·k_B·T·F_n/R_L) [A/√Hz]."""
    return np.sqrt(4.0 * K_BOLTZMANN * temperature * noise_figure / load_resistance)

def receiver_noise(current, sampling_rate, rng, thermal=0.0, shot=True):
    """Ruído de disparo e térmico [A], amostra a amostra, na banda inteira da grade. `thermal` é a
    densidade unilateral de `thermal_density`.
    """
    current = np.asarray(current, dtype=float)
    var = 0.5 * thermal ** 2 * sampling_rate * np.ones_like(current)
    if shot:
        var = var + Q_ELECTRON * np.maximum(current, 0.0) * sampling_rate
    return np.sqrt(var) * rng.standard_normal(current.shape)
