"""Fotodetector p-i-n: detecção quadrática e ruído."""
from __future__ import annotations
import math
import numba
import numpy as np
from ...core.units import Q_ELECTRON, K_BOLTZMANN

def photocurrent(field, responsivity, dark_current=0.0):
    """Corrente R·(|A_x|² + |A_y|²) + I_d [A] de um campo (n_pol, N)."""
    return responsivity * np.sum(np.abs(np.asarray(field)) ** 2, axis=0) + dark_current

def thermal_density(temperature, load_resistance, noise_figure=1.0):
    """Densidade unilateral do ruído térmico, sqrt(4·k_B·T·F_n/R_L) [A/√Hz]."""
    return np.sqrt(4.0 * K_BOLTZMANN * temperature * noise_figure / load_resistance)

def receiver_noise(current, sampling_rate, rng, *, shot: bool, thermal=0.0):
    """Ruído de disparo e térmico [A], amostra a amostra, na banda inteira da grade. `thermal` é a
    densidade unilateral de `thermal_density` (0 = sem ruído térmico).
    """
    current = np.asarray(current, dtype=float)
    z = rng.standard_normal(current.shape)
    thermal_var = 0.5 * thermal ** 2 * sampling_rate
    out = _noise_loop(np.ascontiguousarray(current).ravel(), z.ravel(), float(thermal_var),
                      Q_ELECTRON * float(shot), float(sampling_rate))
    return out.reshape(current.shape)

@numba.njit(cache=True, nogil=True)
def _noise_loop(current, z, thermal_var, charge, sampling_rate):
    """√(σ²_térmico + q·max(I, 0)·f_s)·z, amostra a amostra, na ordem das contas do numpy."""
    out = np.empty(current.shape[0])
    for n in range(current.shape[0]):
        var = thermal_var
        if charge > 0.0:
            var = var + charge * max(current[n], 0.0) * sampling_rate
        out[n] = math.sqrt(var) * z[n]
    return out
