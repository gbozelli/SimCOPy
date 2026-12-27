"""Filtros elétricos passa-baixas, aplicados na FFT."""
from __future__ import annotations
import numpy as np
from scipy import signal
from ...core.device import filter_in_frequency

def lowpass_response(freq, bandwidth, kind, order):
    """Resposta H(f) de um passa-baixas analógico com −3 dB em `bandwidth` [Hz], no eixo da FFT
    `freq` [Hz]. kind = "bessel", o único: fase quase linear, sem sobressinal no pulso.
    """
    wn = 2 * np.pi * bandwidth
    if kind != "bessel":
        raise ValueError(f"filtro desconhecido: {kind!r}")
    b, a = signal.bessel(order, wn, analog=True, norm="mag")
    return signal.freqs(b, a, 2 * np.pi * np.asarray(freq))[1]

def noise_bandwidth(response, freq):
    """Banda equivalente de ruído [Hz]: integral de |H|²/|H(0)|² nas frequências positivas."""
    df = abs(freq[1] - freq[0])
    h2 = np.abs(response) ** 2
    return 0.5 * np.sum(h2) * df / h2[0]

def apply_response(x, response, device: str = "cpu"):
    """Filtra um sinal real pela resposta H(f) dada no eixo da FFT ('cpu' ou 'gpu')."""
    return filter_in_frequency(x, response, device).real
