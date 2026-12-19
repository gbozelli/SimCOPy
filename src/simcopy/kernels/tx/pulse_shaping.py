"""Formatação de pulso de Nyquist do transmissor coerente."""
from __future__ import annotations
import numpy as np

def raised_cosine_response(freq, symbol_rate: float, rolloff: float) -> np.ndarray:
    """H(f) de cosseno levantado no eixo da FFT `freq` [Hz]; H(0) = 1, 0 <= rolloff <= 1."""
    if not 0.0 <= rolloff <= 1.0:
        raise ValueError(f"rolloff = {rolloff} fora de [0, 1]")
    f = np.abs(np.asarray(freq, dtype=float))
    f1, f2 = 0.5 * symbol_rate * (1.0 - rolloff), 0.5 * symbol_rate * (1.0 + rolloff)
    h = np.zeros_like(f)
    h[f <= f1] = 1.0
    if rolloff == 0.0:
        # As raias em |f| = Rs/2 se somam ao dobrar o espectro: 1/2 de cada lado fecha o
        # critério de Nyquist.
        h[np.isclose(f, f1, rtol=1e-9, atol=0.0)] = 0.5
    edge = (f > f1) & (f < f2)
    if rolloff > 0.0:
        h[edge] = 0.5 * (1.0 + np.cos(np.pi * (f[edge] - f1) / (rolloff * symbol_rate)))
    return h

def root_raised_cosine_response(freq, symbol_rate: float, rolloff: float) -> np.ndarray:
    """Raiz do cosseno levantado."""
    return np.sqrt(raised_cosine_response(freq, symbol_rate, rolloff))

def shape_pulses(symbols, samples_per_symbol: int, response) -> np.ndarray:
    """Símbolos complexos -> sinal I + iQ com `samples_per_symbol` amostras por símbolo, filtrado por
    `response` (H(f) no eixo da FFT da saída). O sinal vale o símbolo na amostra
    k·samples_per_symbol.
    """
    a = np.asarray(symbols, dtype=complex)
    sps = int(samples_per_symbol)
    response = np.asarray(response)
    if response.size != a.size * sps:
        raise ValueError(f"H(f) tem {response.size} pontos; {a.size} simbolos x {sps} amostras "
                         f"dao {a.size * sps}")
    impulses = np.zeros(a.size * sps, dtype=complex)
    impulses[::sps] = sps * a
    return np.fft.ifft(np.fft.fft(impulses) * response)
