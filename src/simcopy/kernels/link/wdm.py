"""Multiplexador e demultiplexador WDM."""
from __future__ import annotations
import numpy as np
from ...core.device import filter_in_frequency

def frequency_shift(field, shift, time):
    """Leva o campo (n_pol, N) para a frequência óptica relativa `shift` [Hz] (positivo = azul):
    campo·exp(−i·2π·shift·t).
    """
    return np.asarray(field) * np.exp(-2j * np.pi * shift * np.asarray(time))

def multiplex(fields, shifts, time):
    """Soma dos campos dos canais, cada um levado a shifts[k] [Hz]."""
    return sum(frequency_shift(c, s, time) for c, s in zip(fields, shifts))

def bandpass_response(optical_freq, center, bandwidth, kind, order=1):
    """Transmissão de campo H de um filtro óptico centrado em `center` [Hz], nas frequências ópticas
    relativas `optical_freq`. kind = "rectangular" (1 em [center − B/2, center + B/2)) ou
    "supergaussian" (|H|² = 1/2 nas bordas; order = 1 é a gaussiana).
    """
    x = 2.0 * (np.asarray(optical_freq) - center) / bandwidth
    if kind == "rectangular":
        return ((x >= -1.0) & (x < 1.0)).astype(float)
    if kind == "supergaussian":
        return np.exp(-0.5 * np.log(2.0) * x ** (2 * order))
    raise ValueError(f"filtro desconhecido: {kind!r}")

def apply_optical_filter(field, response, device: str = "cpu"):
    """
    Filtra cada polarização do campo (n_pol, N) pela transmissão H, na ordem dos bins da FFT,
    no processador ou na GPU (device = "cpu" ou "gpu").
    """
    return filter_in_frequency(np.asarray(field), response, device)
