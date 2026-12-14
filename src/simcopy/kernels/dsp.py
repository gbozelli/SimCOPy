"""Processamento digital do receptor coerente: com os símbolos conhecidos e cego."""
from __future__ import annotations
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

def data_aided_receiver(signal, symbols, samples_per_symbol: int, guard: int, *, taps: int = 7,
                        phase_window: int = 21, block_length: int = 64):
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
    delta = np.arctan2(-n3, n2)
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

def _adapt(u: np.ndarray, w: np.ndarray, step: float, radii2: np.ndarray, passes: int) -> np.ndarray:
    """Gradiente estocástico símbolo a símbolo, w <- w + step·y·(R2 − |y|²)·conj(u), com R2 o raio
    de `radii2` mais próximo de |y|².
    """
    single = radii2.size == 1
    for _ in range(passes):
        for k in range(u.shape[0]):
            uk = u[k]
            y = w @ uk
            p = y.real ** 2 + y.imag ** 2
            r = radii2[0] if single else radii2[np.argmin(np.abs(radii2[:, None] - p[None, :]), axis=0)]
            w += (step * (r - p) * y)[:, None] * np.conj(uk)[None, :]
    return w

def adaptive_equalizer(samples, points, taps: int = 7, step: float = 1e-3, cma_passes: int = 4,
                       rde_passes: int = 0) -> np.ndarray:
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

def blind_phase_search(symbols, modulation: str, test_angles: int = 64, window: int = 21) -> np.ndarray:
    """Fase da portadora φ pela busca cega de fase, com `test_angles` ângulos em [0, 2π/S) e janela
    de `window` símbolos. Com (n_pol, n), uma fase só para todas as linhas. Fica a ambiguidade de
    um múltiplo de 2π/S.
    """
    from .mapping import ROTATIONAL_SYMMETRY, nearest_points
    y = np.atleast_2d(np.asarray(symbols, dtype=complex))
    sector = 2.0 * np.pi / ROTATIONAL_SYMMETRY[modulation]
    angles = np.arange(test_angles) * sector / test_angles
    kernel = np.ones(min(int(window), y.shape[1]))
    cost = np.empty((test_angles, y.shape[1]))
    for b, angle in enumerate(angles):
        r = y * np.exp(-1j * angle)
        distance = np.sum(np.abs(r - nearest_points(r, modulation)) ** 2, axis=0)
        cost[b] = np.convolve(distance, kernel, mode="same")
    phase = angles[np.argmin(cost, axis=0)]
    return np.unwrap(phase, period=sector)

def decision_scale(symbols, modulation: str, iterations: int = 2) -> np.ndarray:
    """Leva símbolos (n,) para a escala da constelação, pelo ganho contra as próprias decisões."""
    from .mapping import nearest_points
    z = np.asarray(symbols, dtype=complex)
    for _ in range(iterations):
        d = nearest_points(z, modulation)
        z = z / abs(np.sum(z * np.conj(d)) / np.sum(np.abs(d) ** 2))
    return z

def carrier_recovery(symbols, modulation: str, test_angles: int = 64, window: int = 21):
    """Tira o desvio de frequência (quarta potência, até 1/8 da taxa de símbolos) e a fase da
    portadora (busca cega, conjunta nas duas polarizações) de símbolos (n_pol, n). Devolve
    (símbolos, fase tirada (n_pol, n) [rad], desvio [ciclos por símbolo]).
    """
    from .mapping import ROTATIONAL_SYMMETRY, constellation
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

def blind_receiver(samples, modulation: str, *, taps: int = 7, step: float = 1e-3,
                   cma_passes: int = 4, rde_passes: int = 0, dd_iterations: int = 4,
                   test_angles: int = 64, window: int = 21, stokes: bool = True):
    """Símbolos (n_pol, n) de um sinal a 2 amostras por símbolo, sem os dados: Stokes, equalizador
    adaptativo, recuperação de portadora e `dd_iterations` ajustes dirigidos por decisão. Devolve
    (símbolos, desvio [ciclos por símbolo]).
    """
    from .mapping import constellation, nearest_points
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
