"""Filtros elétricos passa-baixas, aplicados na FFT."""
from __future__ import annotations
import numpy as np
from scipy import signal

def lowpass_response(freq, bandwidth, kind, order):
    """Resposta H(f) de um passa-baixas analógico com −3 dB em `bandwidth` [Hz], no eixo da FFT
    `freq` [Hz]. kind = "bessel" ou "butterworth".
    """
    wn = 2 * np.pi * bandwidth
    if kind == "bessel":
        b, a = signal.bessel(order, wn, analog=True, norm="mag")
    elif kind == "butterworth":
        b, a = signal.butter(order, wn, analog=True)
    else:
        raise ValueError(f"filtro desconhecido: {kind!r}")
    return signal.freqs(b, a, 2 * np.pi * np.asarray(freq))[1]

def noise_bandwidth(response, freq):
    """Banda equivalente de ruído [Hz]: integral de |H|²/|H(0)|² nas frequências positivas."""
    df = abs(freq[1] - freq[0])
    h2 = np.abs(response) ** 2
    return 0.5 * np.sum(h2) * df / h2[0]

def apply_response(x, response):
    """Filtra um sinal real pela resposta H(f) dada no eixo da FFT."""
    return np.fft.ifft(np.fft.fft(x) * response).real
