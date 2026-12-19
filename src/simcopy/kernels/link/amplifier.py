"""Amplificador óptico concentrado: ganho e ruído de ASE."""
from __future__ import annotations
import numpy as np
from ...core.units import H_PLANCK

def ase_psd(n_sp, gain, frequency):
    """Densidade espectral da ASE por polarização [W/Hz]."""
    return n_sp * H_PLANCK * frequency * (gain - 1.0)

def nsp_from_noise_figure(noise_figure, gain):
    """Fator de emissão espontânea n_sp que dá a figura de ruído F_n (linear) no ganho G (linear)."""
    if np.any(np.asarray(gain) <= 1.0):
        raise ValueError(f"n_sp só é definido com ganho > 1 (G = {gain})")
    return (gain * noise_figure - 1.0) / (2.0 * (gain - 1.0))

def amplify(field, gain, psd, sampling_rate, rng=None):
    """Campo (n_pol, N) amplificado: sqrt(G)·campo + ASE gaussiana circular de densidade `psd`
    [W/Hz] em cada polarização, na banda inteira da grade (`sampling_rate`). Sem `rng`, só o ganho.
    Um campo (1, N) sai (2, N), com a ASE nas duas polarizações.
    """
    field = np.asarray(field, dtype=complex)
    if field.shape[0] == 1:
        field = np.vstack([field, np.zeros_like(field)])
    out = np.sqrt(gain) * field
    if rng is not None and psd > 0.0:
        sigma = np.sqrt(psd * sampling_rate / 2.0)
        out = out + sigma * (rng.standard_normal(field.shape) + 1j * rng.standard_normal(field.shape))
    return out
