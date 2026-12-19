"""DSP com os símbolos transmitidos conhecidos: instante, frequência, fase, polarização e
equalizador. Fica na medida porque usa os próprios símbolos como referência; o bloco que a usa é
o 'components/rx/data_aided.py', com uma exceção no import-linter.
"""
from __future__ import annotations
import numpy as np

def timing_and_frequency(signal, symbols, samples_per_symbol: int, first_symbol: int = 0,
                         last_symbol: int | None = None) -> tuple[int, float]:
    """(atraso [amostras], rotação de fase por símbolo [rad]) entre o sinal (n_pol, N) e os
    símbolos (n_pol, n_sym), pelo produto diferencial. Não depende da polarização nem da fase da
    portadora; vale para |Δf| < Rs/2.
    """
    x = np.atleast_2d(np.asarray(signal, dtype=complex))
    a = np.atleast_2d(np.asarray(symbols, dtype=complex))
    sps, n = int(samples_per_symbol), x.shape[1]
    last = a.shape[1] if last_symbol is None else last_symbol
    received = np.sum(x * np.conj(np.roll(x, sps, axis=1)), axis=0)
    sent = np.sum(a[:, first_symbol + 1:last] * np.conj(a[:, first_symbol:last - 1]), axis=0)
    impulses = np.zeros(n, dtype=complex)
    impulses[(first_symbol + 1) * sps:last * sps:sps] = sent
    corr = np.fft.ifft(np.fft.fft(received) * np.conj(np.fft.fft(impulses)))
    d = int(np.argmax(np.abs(corr)))
    rotation = float(np.angle(corr[d]))
    return (d - n if d > n // 2 else d), rotation

def _moving_average(z: np.ndarray, length: int) -> np.ndarray:
    """Media movel centrada de `length` pontos (encolhe nas bordas)."""
    if length <= 1:
        return z
    kernel = np.ones(length)
    return np.convolve(z, kernel, mode="same") / np.convolve(np.ones(z.size), kernel, mode="same")

def _least_squares_matrix(received: np.ndarray, sent: np.ndarray) -> np.ndarray:
    """H (n_pol, n_pol) de minimos quadrados em received ~ H @ sent."""
    return (received @ sent.conj().T) @ np.linalg.inv(sent @ sent.conj().T)

def carrier_and_polarization(received, sent, block_length: int, phase_window: int):
    """Fase da portadora φ (n,) e matriz de polarização H (n_pol, n_pol), com os símbolos
    conhecidos: received = exp(iφ)·H @ sent + ruído.
    """
    r = np.atleast_2d(np.asarray(received, dtype=complex))
    a = np.atleast_2d(np.asarray(sent, dtype=complex))
    n = r.shape[1]
    block_length = max(4 * r.shape[0], min(int(block_length), n))
    starts = np.arange(0, n - block_length + 1, block_length)
    centers = starts + 0.5 * (block_length - 1)
    theta = np.zeros(starts.size)
    reference = None
    for b, s in enumerate(starts):
        h = _least_squares_matrix(r[:, s:s + block_length], a[:, s:s + block_length])
        if reference is None:
            reference = h.copy()
            continue
        theta[b] = np.angle(np.vdot(reference, h))
        reference += h * np.exp(-1j * theta[b])
    theta = np.unwrap(theta)
    phi = np.interp(np.arange(n), centers, theta)
    h = _least_squares_matrix(r * np.exp(-1j * phi), a)
    for _ in range(2):                # fase fina e H de novo, com a fase melhor
        y = np.linalg.solve(h, r * np.exp(-1j * phi))
        z = _moving_average(np.sum(y * np.conj(a), axis=0), phase_window)
        phi = phi + np.angle(z)
        h = _least_squares_matrix(r * np.exp(-1j * phi), a)
    return phi, h

def least_squares_equalizer(samples, sent, taps: int):
    """Equalizador linear de mínimos quadrados com `taps` coeficientes espaçados de meio símbolo.
    samples (n_pol, 2n), com a amostra 2k no instante do símbolo k; sent (n_pol, n). Bordas
    periódicas.
    """
    u = np.atleast_2d(np.asarray(samples, dtype=complex))
    a = np.atleast_2d(np.asarray(sent, dtype=complex))
    n_pol, n = a.shape
    if taps < 1 or taps % 2 == 0:
        raise ValueError(f"taps = {taps}: use um numero impar de coeficientes")
    offsets = np.arange(taps) - taps // 2
    idx = (2 * np.arange(n)[:, None] + offsets[None, :]) % u.shape[1]
    regressors = np.concatenate([u[q][idx] for q in range(n_pol)], axis=1)      # (n, n_pol*taps)
    gram = regressors.conj().T @ regressors
    weights = np.linalg.solve(gram, regressors.conj().T @ a.T)                  # (n_pol*taps, n_pol)
    return (regressors @ weights).T

def data_aided_receiver(signal, symbols, samples_per_symbol: int, guard: int, *, taps: int,
                        phase_window: int, block_length: int):
    """Símbolos equalizados (n_pol, n_medidos) e atraso [amostras], com os símbolos conhecidos. Os
    `guard` símbolos de cada borda ficam fora.
    """
    x = np.atleast_2d(np.asarray(signal, dtype=complex))
    a_all = np.atleast_2d(np.asarray(symbols, dtype=complex))
    sps = int(samples_per_symbol)
    if sps % 2:
        raise ValueError(f"{sps} amostras por simbolo: o equalizador pede um numero par")
    first, last = guard, a_all.shape[1] - guard
    if last - first < 4 * max(block_length, taps):
        raise ValueError(f"guarda de {guard} simbolos por borda deixa {max(last - first, 0)} "
                         f"simbolos: poucos para o receptor")
    a = a_all[:, first:last]
    delay, rotation = timing_and_frequency(x, a_all, sps, first, last)
    x = x * np.exp(-1j * rotation * np.arange(x.shape[1]) / sps)      # tira o desvio de frequencia
    k = np.arange(first, last)
    on_time = x[:, (k * sps + delay) % x.shape[1]]
    phi, h = carrier_and_polarization(on_time, a, block_length, phase_window)
    # 2 amostras por simbolo, com a fase de cada simbolo aplicada as suas duas amostras
    idx2 = ((np.arange(2 * k.size) * (sps // 2)) + first * sps + delay) % x.shape[1]
    u = np.linalg.solve(h, x[:, idx2] * np.exp(-1j * np.repeat(phi, 2)))
    y = least_squares_equalizer(u, a, taps)
    y = y * np.exp(-1j * np.angle(_moving_average(np.sum(y * np.conj(a), axis=0), phase_window)))
    gains = np.sum(y * np.conj(a), axis=1) / np.sum(np.abs(a) ** 2, axis=1)
    return y / gains[:, None], delay
