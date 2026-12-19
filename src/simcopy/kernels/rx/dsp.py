"""Processamento digital do receptor coerente: compensação da dispersão, desvio de frequência e
receptor cego."""
from __future__ import annotations
import numba
import numpy as np

def dispersion_compensation_response(freq, beta2_length: float, frequency_shift: float = 0.0,
                                     beta3_length: float = 0.0):
    """H(f) que desfaz a dispersão acumulada `beta2_length` [s²] e `beta3_length` [s³].
    `frequency_shift`: desvio [Hz] do canal e do oscilador local, que desloca o espectro na mistura.
    """
    omega = 2.0 * np.pi * (np.asarray(freq, dtype=float) - frequency_shift)
    return np.exp(-0.5j * beta2_length * omega ** 2 + (1j / 6.0) * beta3_length * omega ** 3)

def estimate_frequency_offset(signal, sampling_rate: float, max_offset: float) -> float:
    """Desvio de frequência [Hz] de um sinal (n_pol, N) pela raia da quarta potência, procurada em
    |f| <= 4·max_offset e refinada por parábola. Positivo: o sinal gira como exp(+i·2π·desvio·t).
    """
    x = np.atleast_2d(np.asarray(signal, dtype=complex))
    n = x.shape[1]
    spectrum = np.sum(np.abs(np.fft.fft(x ** 4, axis=1)) ** 2, axis=0)
    freq = np.fft.fftfreq(n, 1.0 / sampling_rate)
    inside = np.abs(freq) <= 4.0 * max_offset
    k = int(np.flatnonzero(inside)[np.argmax(spectrum[inside])])
    three = spectrum[[(k - 1) % n, k, (k + 1) % n]]
    if np.any(three <= 0.0):                      # raia sozinha (sinal sem ruido): sem refinar
        return float(freq[k] / 4.0)
    left, mid, right = np.log(three)
    denom = left - 2.0 * mid + right
    shift = 0.0 if denom == 0.0 else 0.5 * (left - right) / denom
    return float((freq[k] + shift * sampling_rate / n) / 4.0)

# ------------------------------------------------ DSP cego: sem os simbolos transmitidos ------

def stokes_polarization_demux(samples) -> np.ndarray:
    """Separa as duas polarizações de um sinal (2, N) pelo espaço de Stokes, sem os símbolos. Não
    corrige a fase entre X e Y nem a PMD.
    """
    x = np.asarray(samples, dtype=complex)
    if x.shape[0] != 2:
        raise ValueError("a separacao pelo espaco de Stokes pede um sinal de duas polarizacoes")
    ex, ey = x
    s = np.array([np.abs(ex) ** 2 - np.abs(ey) ** 2, 2.0 * np.real(ex * np.conj(ey)),
                  -2.0 * np.imag(ex * np.conj(ey))])
    _, vectors = np.linalg.eigh(s @ s.T / s.shape[1])
    n1, n2, n3 = vectors[:, 0]                    # normal do plano (menor autovalor)
    # vetor de Jones cujo vetor de Stokes e a normal: (cos(chi), sin(chi)*exp(i*delta))
    chi = 0.5 * np.arccos(np.clip(n1, -1.0, 1.0))
    delta = np.arctan2(n3, n2)
    a, b = np.cos(chi), np.sin(chi) * np.exp(1j * delta)
    jones = np.array([[np.conj(a), np.conj(b)], [-b, a]])      # unitaria: leva (a, b) para (1, 0)
    return jones @ x

def modulus_radii(points) -> tuple[float, np.ndarray]:
    """(R2 do módulo constante, raios ao quadrado distintos) da constelação normalizada para
    potência unitária.
    """
    c = np.asarray(points, dtype=complex)
    c = c / np.sqrt(np.mean(np.abs(c) ** 2))
    p = np.abs(c) ** 2
    return float(np.mean(p ** 2) / np.mean(p)), np.unique(np.round(p, 9))

def _regressors(samples: np.ndarray, taps: int) -> np.ndarray:
    """(n, n_pol*taps): para cada simbolo k, as `taps` amostras em torno da amostra 2*k, de cada
    polarizacao. Bordas periodicas."""
    n = samples.shape[1] // 2
    idx = (2 * np.arange(n)[:, None] + (np.arange(taps) - taps // 2)[None, :]) % samples.shape[1]
    return np.concatenate([row[idx] for row in samples], axis=1)

@numba.njit(cache=True, nogil=True)
def _adapt_loop(u, w, step, radii2, passes):
    n_out, n_in = w.shape
    y = np.empty(n_out, dtype=np.complex128)
    for _ in range(passes):
        for k in range(u.shape[0]):
            for j in range(n_out):
                acc = 0j
                for m in range(n_in):
                    acc += w[j, m] * u[k, m]
                y[j] = acc
            for j in range(n_out):
                p = y[j].real ** 2 + y[j].imag ** 2
                r = radii2[0]
                for q in range(1, radii2.size):          # raio mais próximo de |y|²
                    if abs(radii2[q] - p) < abs(r - p):
                        r = radii2[q]
                g = step * (r - p) * y[j]
                for m in range(n_in):
                    w[j, m] += g * np.conj(u[k, m])
    return w

def _adapt(u: np.ndarray, w: np.ndarray, step: float, radii2: np.ndarray, passes: int) -> np.ndarray:
    """Gradiente estocástico símbolo a símbolo, w <- w + step·y·(R2 − |y|²)·conj(u), com R2 o raio
    de `radii2` mais próximo de |y|². O laço é compilado pelo Numba ('_adapt_loop'): cada passo
    depende do anterior, e em Python puro quase todo o tempo seria do interpretador. O Numba
    libera o interpretador durante o laço, e os canais podem se adaptar em threads paralelas.
    """
    return _adapt_loop(np.ascontiguousarray(u, dtype=np.complex128),
                       np.ascontiguousarray(w, dtype=np.complex128), float(step),
                       np.ascontiguousarray(radii2, dtype=np.float64), int(passes))

def adaptive_equalizer(samples, points, taps: int, step: float, cma_passes: int,
                       rde_passes: int) -> np.ndarray:
    """Equalizador adaptativo cego n_pol × n_pol, com `taps` coeficientes a 2 amostras por símbolo:
    módulo constante (`cma_passes`) e dirigido por raio (`rde_passes`). Devolve (n_pol, n)
    símbolos de potência unitária, ainda com a fase da portadora.
    """
    x = np.atleast_2d(np.asarray(samples, dtype=complex))
    n_pol = x.shape[0]
    if taps < 1 or taps % 2 == 0:
        raise ValueError(f"taps = {taps}: use um numero impar de coeficientes")
    x = x / np.sqrt(np.mean(np.abs(x) ** 2, axis=1, keepdims=True))
    u = _regressors(x, taps)
    r2, radii2 = modulus_radii(points)
    w = np.zeros((n_pol, n_pol * taps), dtype=complex)
    for p in range(n_pol):
        w[p, p * taps + taps // 2] = 1.0
    cma = np.array([r2])
    w = _adapt(u, w, step, cma, cma_passes)
    if n_pol == 2:
        # matriz de Jones equivalente: soma dos coeficientes de cada entrada
        jones = w.reshape(2, 2, taps).sum(axis=2)
        singular = abs(np.linalg.det(jones)) < 0.3 * np.linalg.norm(jones[0]) * np.linalg.norm(jones[1])
        if singular:
            wx = w[0].reshape(2, taps)
            w[1] = np.concatenate([-np.conj(wx[1, ::-1]), np.conj(wx[0, ::-1])])
            w = _adapt(u, w, step, cma, cma_passes)
    if radii2.size > 1 and rde_passes > 0:
        w = _adapt(u, w, step, radii2, rde_passes)
    y = (u @ w.T).T
    return y / np.sqrt(np.mean(np.abs(y) ** 2, axis=1, keepdims=True))

@numba.njit(cache=True, nogil=True, inline="always")
def _axis_distance(v, levels):
    """Distância ao quadrado de v ao nível mais próximo de um eixo: levels = 0 decide pelo sinal
    (±1); levels = m decide entre m níveis de −1 a 1."""
    if levels == 0:
        d = v - (-1.0 if v < 0 else 1.0)
        return d * d
    m1 = levels - 1
    idx = np.floor((v * m1 + m1) / 2.0 + 0.5)       # round, com empate para cima
    if (v * m1 + m1) / 2.0 + 0.5 == idx and idx % 2 == 1:
        idx -= 1                                    # empate: para o par, como np.round
    idx = min(max(idx, 0.0), float(m1))
    d = v - (2.0 * idx - m1) / m1
    return d * d

@numba.njit(cache=True, nogil=True)
def _phase_search_loop(y, angles, real_levels, imag_levels, window):
    """Índice do ângulo de menor custo para cada símbolo: o custo é a soma, nas polarizações e
    numa janela de `window` símbolos centrada, da distância ao ponto mais próximo depois de girar
    pelo ângulo. imag_levels = -1: a constelação não tem eixo imaginário (BPSK)."""
    n_pol, n = y.shape
    before = window // 2                             # a janela de np.convolve(..., "same")
    after = window - 1 - before
    best = np.full(n, np.inf)
    index = np.zeros(n, dtype=np.int64)
    distance = np.empty(n)
    for b in range(angles.size):
        c, s = np.cos(angles[b]), np.sin(angles[b])
        for k in range(n):
            total = 0.0
            for p in range(n_pol):
                re = y[p, k].real * c + y[p, k].imag * s
                im = y[p, k].imag * c - y[p, k].real * s
                total += _axis_distance(re, real_levels)
                total += im * im if imag_levels < 0 else _axis_distance(im, imag_levels)
            distance[k] = total
        running = 0.0
        for k in range(min(after + 1, n)):
            running += distance[k]
        for k in range(n):
            if running < best[k]:
                best[k], index[k] = running, b
            if k + after + 1 < n:
                running += distance[k + after + 1]
            if k - before >= 0:
                running -= distance[k - before]
    return index

def blind_phase_search(symbols, modulation: str, test_angles: int, window: int) -> np.ndarray:
    """Fase da portadora φ pela busca cega de fase, com `test_angles` ângulos em [0, 2π/S) e janela
    de `window` símbolos. Com (n_pol, n), uma fase só para todas as linhas. Fica a ambiguidade de
    um múltiplo de 2π/S. O laço é compilado pelo Numba ('_phase_search_loop'), e a soma na janela
    é corrida, em vez de uma convolução por ângulo.
    """
    from ..common.mapping import BITS_PER_SYMBOL, ROTATIONAL_SYMMETRY, SQUARE_QAM
    y = np.ascontiguousarray(np.atleast_2d(np.asarray(symbols, dtype=complex)))
    sector = 2.0 * np.pi / ROTATIONAL_SYMMETRY[modulation]
    angles = np.arange(test_angles) * sector / test_angles
    if modulation in SQUARE_QAM:
        real_levels = imag_levels = 2 ** (BITS_PER_SYMBOL[modulation] // 2)
    else:
        real_levels, imag_levels = 0, (-1 if modulation == "BPSK" else 0)
    index = _phase_search_loop(y, angles, real_levels, imag_levels,
                               min(int(window), y.shape[1]))
    return np.unwrap(angles[index], period=sector)

# Passadas do ganho contra as próprias decisões
DECISION_SCALE_ITERATIONS = 2

def decision_scale(symbols, modulation: str,
                   iterations: int = DECISION_SCALE_ITERATIONS) -> np.ndarray:
    """Leva símbolos (n,) para a escala da constelação, pelo ganho contra as próprias decisões."""
    from ..common.mapping import nearest_points
    z = np.asarray(symbols, dtype=complex)
    for _ in range(iterations):
        d = nearest_points(z, modulation)
        z = z / abs(np.sum(z * np.conj(d)) / np.sum(np.abs(d) ** 2))
    return z

def carrier_recovery(symbols, modulation: str, test_angles: int, window: int):
    """Tira o desvio de frequência (quarta potência, até 1/8 da taxa de símbolos) e a fase da
    portadora (busca cega, conjunta nas duas polarizações) de símbolos (n_pol, n). Devolve
    (símbolos, fase tirada (n_pol, n) [rad], desvio [ciclos por símbolo]).
    """
    from ..common.mapping import ROTATIONAL_SYMMETRY, constellation
    y = np.atleast_2d(np.asarray(symbols, dtype=complex))
    rms = np.sqrt(np.mean(np.abs(constellation(modulation)) ** 2))
    offset = estimate_frequency_offset(y, 1.0, 1.0 / 8.0)
    ramp = 2.0 * np.pi * offset * np.arange(y.shape[1])
    rows = [decision_scale(row * np.exp(-1j * ramp) / np.sqrt(np.mean(np.abs(row) ** 2)) * rms,
                           modulation) for row in y]
    phis = [blind_phase_search(row, modulation, test_angles, window) for row in rows]
    if len(rows) == 2:
        symmetry = ROTATIONAL_SYMMETRY[modulation]
        delta = np.angle(np.mean(np.exp(1j * symmetry * (phis[1] - phis[0])))) / symmetry
        joint = blind_phase_search(np.array([rows[0], rows[1] * np.exp(-1j * delta)]), modulation,
                                   test_angles, window)
        phis = [joint, joint + delta]
    out = [decision_scale(row * np.exp(-1j * phi), modulation) for row, phi in zip(rows, phis)]
    return np.array(out), np.array([ramp + phi for phi in phis]), float(offset)

def blind_receiver(samples, modulation: str, *, taps: int, step: float, cma_passes: int,
                   rde_passes: int, dd_iterations: int, test_angles: int, window: int,
                   stokes: bool):
    """Símbolos (n_pol, n) de um sinal a 2 amostras por símbolo, sem os dados: Stokes, equalizador
    adaptativo, recuperação de portadora e `dd_iterations` ajustes dirigidos por decisão. Devolve
    (símbolos, desvio [ciclos por símbolo]).
    """
    from ..common.mapping import constellation, nearest_points
    x = np.atleast_2d(np.asarray(samples, dtype=complex))
    if x.shape[1] % 2:
        raise ValueError("o receptor cego pede 2 amostras por simbolo (numero par de amostras)")
    if stokes and x.shape[0] == 2:
        x = stokes_polarization_demux(x)
    points = constellation(modulation)
    y = adaptive_equalizer(x, points, taps, step, cma_passes, rde_passes)
    z, phases, offset = carrier_recovery(y, modulation, test_angles, window)
    if dd_iterations > 0:
        u = _regressors(x / np.sqrt(np.mean(np.abs(x) ** 2, axis=1, keepdims=True)), taps)
        gram = u.conj().T @ u
        for _ in range(dd_iterations):
            target = nearest_points(z, modulation) * np.exp(1j * phases)
            weights = np.linalg.solve(gram, u.conj().T @ target.T)
            z, phases, offset = carrier_recovery((u @ weights).T, modulation, test_angles, window)
    return z, offset
