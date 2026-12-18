"""Medida do receptor coerente: sincronismo, EVM, BER, fator Q, MI e GMI."""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from scipy.special import erfc, erfcinv
from .q_factor import ber_from_q, level_statistics, q_factor
from .data_aided import data_aided_receiver
from .information import information_rates
from ..common.mapping import (BINARY_PER_QUADRATURE, BITS_PER_SYMBOL, ROTATIONAL_SYMMETRY,
                              constellation, decision_components, demap, map_bits, nearest_points)

@dataclass(frozen=True)
class CoherentMeasurement:
    q: float                      # fator Q das decisoes binarias, ou o equivalente
    ber_q: float                  # (1/2)*erfc(Q/sqrt(2))
    ber_counted: float            # erros / bits
    errors: int
    n_bits: int                   # bits usados na medida (sem as guardas)
    evm: float                    # EVM rms (1 = 100 %)
    snr_db: float                 # -20*log10(EVM)
    gain: float                   # |g|: amplitude recebida de um nivel unitario [unidade do sinal]
    phase: float                  # arg(g) [rad]: rotacao constante da constelacao
    delay: int                    # amostras do centro do simbolo transmitido ao instante de decisao
    first_symbol: int             # primeiro simbolo medido
    last_symbol: int              # ultimo simbolo medido + 1
    ser: float = 0.0              # erros de simbolo / simbolos
    symbol_errors: int = 0
    n_symbols: int = 0            # simbolos usados na medida, somando as polarizacoes
    snr_db_pol: tuple = ()        # por polarizacao (X, Y)
    ber_pol: tuple = ()
    ser_pol: tuple = ()
    mi: float = 0.0               # informacao mutua [bits por simbolo, por polarizacao]
    gmi: float = 0.0              # informacao mutua generalizada [bits por simbolo, por polarizacao]
    mi_pol: tuple = ()
    gmi_pol: tuple = ()
    phase_slips: int = 0          # saltos de fase do receptor cego, contados contra os dados

def ber_square_qam(snr, modulation: str):
    """BER de um QAM quadrado com Gray e ruído gaussiano (vizinho mais próximo), para a SNR linear
    Es/N0.
    """
    k = BITS_PER_SYMBOL[modulation]
    m = 2 ** k
    return (4.0 / k) * (1.0 - 1.0 / np.sqrt(m)) * 0.5 * erfc(
        np.sqrt(3.0 * np.asarray(snr, dtype=float) / (2.0 * (m - 1))))

def ber_16qam(snr):
    """BER do 16QAM: (3/8)·erfc(√(SNR/10))."""
    return ber_square_qam(snr, "16QAM")

def symbol_metrics(received, bits, modulation: str, *, gain: float, phase: float, delay: int,
                   first_symbol: int, last_symbol: int, phase_slips: int = 0) -> CoherentMeasurement:
    """Métricas de símbolos já normalizados (n_pol, n) contra os bits transmitidos (n_pol, n·k):
    EVM, erros de símbolo e de bit, MI e GMI, no total e por polarização.
    """
    y = np.atleast_2d(np.asarray(received, dtype=complex))
    b = np.atleast_2d(np.asarray(bits)).astype(np.uint8)
    a = np.array([map_bits(row, modulation) for row in b])
    noise = np.sum(np.abs(y - a) ** 2, axis=1)
    power = np.sum(np.abs(a) ** 2, axis=1)
    bit_errors = np.array([np.count_nonzero(demap(y[p], modulation) != b[p]) for p in range(y.shape[0])])
    sym_errors = np.array([np.count_nonzero(nearest_points(y[p], modulation) != a[p])
                           for p in range(y.shape[0])])
    evm = float(np.sqrt(noise.sum() / power.sum()))
    if modulation in BINARY_PER_QUADRATURE:
        parts = [decision_components(y[p], b[p], modulation) for p in range(y.shape[0])]
        values = np.concatenate([v for v, _ in parts])
        high = np.concatenate([h for _, h in parts])
        q = float("nan")
        if high.any() and not high.all():
            q = float(q_factor(*level_statistics(values, high)))
        ber_q = float(ber_from_q(q))
    else:
        ber_q = float(ber_square_qam(1.0 / evm ** 2, modulation)) if evm > 0 else 0.0
        q = float(np.sqrt(2.0) * erfcinv(2.0 * ber_q)) if ber_q > 0 else float("inf")
    with np.errstate(divide="ignore"):
        snr_pol = tuple(float(v) for v in -10.0 * np.log10(noise / power))
    points = constellation(modulation)
    rates = [information_rates(y[p], a[p], points) for p in range(y.shape[0])]
    return CoherentMeasurement(
        q=q, ber_q=ber_q, ber_counted=float(bit_errors.sum() / b.size), errors=int(bit_errors.sum()),
        n_bits=int(b.size), evm=evm,
        snr_db=float(-20.0 * np.log10(evm)) if evm > 0 else float("inf"),
        gain=float(gain), phase=float(phase), delay=int(delay), first_symbol=int(first_symbol),
        last_symbol=int(last_symbol), ser=float(sym_errors.sum() / a.size),
        symbol_errors=int(sym_errors.sum()), n_symbols=int(a.size), snr_db_pol=snr_pol,
        ber_pol=tuple(float(e / b.shape[1]) for e in bit_errors),
        ser_pol=tuple(float(e / a.shape[1]) for e in sym_errors),
        mi=float(np.mean([r[0] for r in rates])), gmi=float(np.mean([r[1] for r in rates])),
        mi_pol=tuple(float(r[0]) for r in rates), gmi_pol=tuple(float(r[1]) for r in rates),
        phase_slips=int(phase_slips))

def measure_data_aided(signal, bits, modulation: str, samples_per_symbol: int, guard: int, *,
                       taps: int, phase_window: int, block_length: int):
    """Medida com o DSP de símbolos conhecidos. `signal` (n_pol, N) já sem dispersão; `bits`
    (n_pol, n_sym·k). Devolve (medida, símbolos equalizados).
    """
    b = np.atleast_2d(np.asarray(bits)).astype(np.uint8)
    k_bits = BITS_PER_SYMBOL[modulation]
    a = np.array([map_bits(row, modulation) for row in b])
    y, delay = data_aided_receiver(signal, a, samples_per_symbol, guard, taps=taps,
                                   phase_window=phase_window, block_length=block_length)
    first, last = guard, a.shape[1] - guard
    m = symbol_metrics(y, b[:, first * k_bits:last * k_bits], modulation, gain=1.0, phase=0.0,
                       delay=delay, first_symbol=first, last_symbol=last)
    return m, y

# ------------------------------------------------------------------- receptor cego -------------
SYNC_BLOCK = 128          # simbolos por bloco da correlacao que casa a saida cega com os dados
SYNC_MAX_LAG = 16         # atraso maximo procurado [simbolos]: o equalizador desloca poucos simbolos

def align_to_transmitted(symbols, sent, modulation: str):
    """Casa a saída do receptor cego (n_pol, n) com os símbolos transmitidos: polarização, atraso
    (até SYNC_MAX_LAG símbolos) e giro de múltiplo de 2π/S, em blocos de SYNC_BLOCK símbolos.
    Devolve (símbolos alinhados, saltos de fase, atrasos por polarização).
    """
    y = np.atleast_2d(np.asarray(symbols, dtype=complex))
    a = np.atleast_2d(np.asarray(sent, dtype=complex))
    n_pol, n = a.shape
    block = min(SYNC_BLOCK, n)
    usable = (n // block) * block
    sector = 2.0 * np.pi / ROTATIONAL_SYMMETRY[modulation]
    lags = np.arange(-SYNC_MAX_LAG, SYNC_MAX_LAG + 1)
    score = np.zeros((n_pol, n_pol, lags.size))
    for p in range(n_pol):
        for j, lag in enumerate(lags):
            shifted = np.roll(y[p], -lag)[:usable]
            for q in range(n_pol):
                c = np.sum((shifted * np.conj(a[q, :usable])).reshape(-1, block), axis=1)
                score[p, q, j] = np.sum(np.abs(c) ** 2)
    best = score.max(axis=2)
    if n_pol == 2 and best[0, 1] + best[1, 0] > best[0, 0] + best[1, 1]:
        order = (1, 0)                    # a saida 1 e a polarizacao X transmitida
    else:
        order = tuple(range(n_pol))
    out = np.empty_like(a)
    slips, chosen = 0, []
    for q in range(n_pol):
        p = order[q]
        lag = int(lags[np.argmax(score[p, q])])
        row = np.roll(y[p], -lag)
        c = np.sum((row[:usable] * np.conj(a[q, :usable])).reshape(-1, block), axis=1)
        turns = np.round(np.angle(c) / sector).astype(int) % ROTATIONAL_SYMMETRY[modulation]
        slips += int(np.count_nonzero(np.diff(turns)))
        common = np.bincount(turns).argmax()
        out[q] = row * np.exp(-1j * common * sector)
        chosen.append(lag)
    return out, slips, tuple(chosen)

def measure_blind(symbols, bits, modulation: str, guard: int):
    """Medida do receptor cego: só alinha polarização, atraso e giro. Devolve (medida, símbolos
    alinhados sem as guardas).
    """
    b = np.atleast_2d(np.asarray(bits)).astype(np.uint8)
    k_bits = BITS_PER_SYMBOL[modulation]
    a = np.array([map_bits(row, modulation) for row in b])
    y, slips, lags = align_to_transmitted(symbols, a, modulation)
    first, last = guard, a.shape[1] - guard
    if last - first < 2:
        raise ValueError(f"guarda de {guard} simbolos por borda nao deixa simbolos para medir "
                         f"({a.shape[1]} simbolos na janela)")
    y = y[:, first:last]
    m = symbol_metrics(y, b[:, first * k_bits:last * k_bits], modulation, gain=1.0, phase=0.0,
                       delay=lags[0], first_symbol=first, last_symbol=last, phase_slips=slips)
    return m, y

# ------------------------------------------------------------------- sem DSP -------------------
def symbol_timing(signal, symbols, samples_per_symbol: int) -> int:
    """Atraso d [amostras], entre −N/2 e N/2, que maximiza |Σ signal[k·sps + d]·conj(symbols[k])|."""
    x = np.asarray(signal, dtype=complex)
    a = np.asarray(symbols, dtype=complex)
    sps = int(samples_per_symbol)
    if a.size * sps > x.size:
        raise ValueError(f"{a.size} simbolos x {sps} amostras nao cabem em {x.size} amostras")
    impulses = np.zeros(x.size, dtype=complex)
    impulses[:a.size * sps:sps] = a
    corr = np.fft.ifft(np.fft.fft(x) * np.conj(np.fft.fft(impulses)))
    d = int(np.argmax(np.abs(corr)))
    return d - x.size if d > x.size // 2 else d

def sample_symbols(signal, samples_per_symbol: int, delay: int, first_symbol: int,
                   last_symbol: int) -> np.ndarray:
    """Uma amostra por símbolo, no instante de decisão, dos símbolos first_symbol a last_symbol − 1."""
    x = np.asarray(signal)
    k = np.arange(first_symbol, last_symbol)
    return x[(k * int(samples_per_symbol) + delay) % x.size]

def measure_coherent(signal, bits, modulation: str, samples_per_symbol: int,
                     guard: int) -> CoherentMeasurement:
    """Mede um sinal I + iQ (N,) de uma polarização, sem DSP: instante dos símbolos e ganho
    complexo. Os `guard` símbolos de cada borda ficam fora.
    """
    x = np.asarray(signal, dtype=complex)
    b = np.asarray(bits).astype(np.uint8)
    a = map_bits(b, modulation)
    k_bits = b.size // a.size
    first, last = guard, a.size - guard
    if last - first < 2:
        raise ValueError(f"guarda de {guard} simbolos por borda nao deixa simbolos para medir "
                         f"({a.size} simbolos na janela)")
    delay = symbol_timing(x, a, samples_per_symbol)
    r = sample_symbols(x, samples_per_symbol, delay, first, last)
    a_m = a[first:last]
    b_m = b[first * k_bits:last * k_bits]
    g = np.sum(r * np.conj(a_m)) / np.sum(np.abs(a_m) ** 2)
    if g == 0:
        raise ValueError("sinal recebido sem correlacao com os simbolos transmitidos (ganho nulo)")
    return symbol_metrics(r / g, b_m, modulation, gain=abs(g), phase=np.angle(g), delay=delay,
                          first_symbol=first, last_symbol=last)
