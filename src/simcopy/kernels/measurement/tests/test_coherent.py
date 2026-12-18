import numpy as np
import pytest
from scipy.special import erfc
from simcopy.kernels.measurement.coherent import (ber_square_qam, ber_16qam, symbol_metrics,
                                                  align_to_transmitted, measure_blind,
                                                  symbol_timing, sample_symbols, measure_coherent,
                                                  SYNC_BLOCK)
from simcopy.kernels.common.mapping import BITS_PER_SYMBOL, ROTATIONAL_SYMMETRY, map_bits, demap
from simcopy.kernels.tx.pulse_shaping import raised_cosine_response, shape_pulses


def _bits(name, n_sym, n_pol=1, seed=0):
    return np.random.default_rng(seed).integers(0, 2, (n_pol, n_sym * BITS_PER_SYMBOL[name])).astype(np.uint8)

def _shaped(symbols, sps, rolloff=0.2):
    f = np.fft.fftfreq(symbols.size * sps, 1 / sps)
    return shape_pulses(symbols, sps, raised_cosine_response(f, 1.0, rolloff))

def _awgn(x, snr_db, seed):
    rng = np.random.default_rng(seed)
    s2 = np.mean(np.abs(x)**2) / 10**(snr_db / 10)
    return x + np.sqrt(s2 / 2) * (rng.standard_normal(x.shape) + 1j * rng.standard_normal(x.shape))

@pytest.mark.parametrize("snr_db", [5.0, 10.0, 15.0, 20.0])
def test_ber_16qam_formula(snr_db):
    snr = 10**(snr_db / 10)
    assert ber_16qam(snr) == pytest.approx(3 / 8 * erfc(np.sqrt(snr / 10)), abs=0, rel=1e-12)

@pytest.mark.parametrize("name, snr_db", [("16QAM", 14.0), ("16QAM", 16.0), ("64QAM", 18.0), ("64QAM", 20.0)])
def test_square_qam_ber_matches_monte_carlo(name, snr_db):
    b = _bits(name, 400_000)[0]
    a = map_bits(b, name)
    y = _awgn(a, snr_db, 1)
    counted = np.mean(demap(y, name) != b)
    assert ber_square_qam(10**(snr_db / 10), name) == pytest.approx(counted, rel=0.1)

@pytest.mark.parametrize("name", ["QPSK", "16QAM"])
@pytest.mark.parametrize("sps", [2, 4, 8])
@pytest.mark.parametrize("delay", [0, 5, -7])
def test_symbol_timing(name, sps, delay):
    a = map_bits(_bits(name, 512)[0], name)
    x = np.roll(_shaped(a, sps), delay) * np.exp(0.7j)
    assert symbol_timing(x, a, sps) == delay

@pytest.mark.parametrize("sps", [2, 4])
@pytest.mark.parametrize("delay", [0, 3])
def test_sample_symbols(sps, delay):
    x = np.arange(100 * sps)
    assert np.array_equal(sample_symbols(x, sps, delay, 10, 20), np.arange(10, 20) * sps + delay)

@pytest.mark.parametrize("name", list(BITS_PER_SYMBOL))
@pytest.mark.parametrize("gain, phase", [(1.0, 0.0), (3e-3, 1.2), (50.0, -2.5)])
@pytest.mark.parametrize("delay", [0, 9])
def test_measure_coherent_noiseless(name, gain, phase, delay):
    b = _bits(name, 1024)[0]
    x = gain * np.exp(1j * phase) * np.roll(_shaped(map_bits(b, name), 4), delay)
    m = measure_coherent(x, b, name, 4, guard=16)
    assert m.errors == 0 and m.symbol_errors == 0
    assert m.evm == pytest.approx(0.0, abs=1e-9)
    assert m.gain == pytest.approx(gain, rel=1e-9)
    assert np.angle(np.exp(1j * (m.phase - phase))) == pytest.approx(0.0, abs=1e-9)
    assert m.delay == delay
    assert (m.first_symbol, m.last_symbol) == (16, 1024 - 16)
    assert m.n_bits == (1024 - 32) * BITS_PER_SYMBOL[name]

@pytest.mark.parametrize("name", ["QPSK", "16QAM"])
@pytest.mark.parametrize("snr_db", [12.0, 18.0])
def test_measure_coherent_snr(name, snr_db):
    b = _bits(name, 20_000)[0]
    a = map_bits(b, name)
    x = np.repeat(_awgn(a, snr_db, 2), 2)
    m = measure_coherent(x, b, name, 2, guard=0)
    assert m.snr_db == pytest.approx(snr_db, abs=0.15)

@pytest.mark.parametrize("snr_db", [4.0, 7.0])
@pytest.mark.parametrize("name", ["BPSK", "QPSK"])
def test_binary_q_factor_predicts_counted_ber(snr_db, name):
    b = _bits(name, 200_000, seed=3)[0]
    x = np.repeat(_awgn(map_bits(b, name), snr_db, 4), 2)
    m = measure_coherent(x, b, name, 2, guard=0)
    assert m.ber_q == pytest.approx(m.ber_counted, rel=0.1)

@pytest.mark.parametrize("guard", [512, 600])
def test_measure_coherent_refuses_large_guard(guard):
    b = _bits("QPSK", 1024)[0]
    with pytest.raises(ValueError):
        measure_coherent(_shaped(map_bits(b, "QPSK"), 2), b, "QPSK", 2, guard)

@pytest.mark.parametrize("name", ["QPSK", "16QAM"])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_symbol_metrics_per_polarization(name, n_pol):
    b = _bits(name, 2000, n_pol)
    a = np.array([map_bits(row, name) for row in b])
    snrs = [12.0, 18.0][:n_pol]
    y = np.array([_awgn(a[p], snrs[p], p) for p in range(n_pol)])
    m = symbol_metrics(y, b, name, gain=1.0, phase=0.0, delay=0, first_symbol=0, last_symbol=2000)
    assert m.snr_db_pol == pytest.approx(snrs, abs=0.3)
    assert len(m.ber_pol) == len(m.mi_pol) == n_pol
    assert m.n_symbols == 2000 * n_pol

@pytest.mark.parametrize("name", ["QPSK", "16QAM", "64QAM"])
@pytest.mark.parametrize("swap", [False, True])
@pytest.mark.parametrize("lags", [(0, 0), (3, -5)])
@pytest.mark.parametrize("turn", [0, 1, 3])
def test_align_undoes_swap_lag_and_turn(name, swap, lags, turn):
    b = _bits(name, 2048, 2, seed=5)
    a = np.array([map_bits(row, name) for row in b])
    sector = 2 * np.pi / ROTATIONAL_SYMMETRY[name]
    y = np.array([np.roll(a[p], lags[p]) for p in range(2)]) * np.exp(1j * turn * sector)
    if swap:
        y = y[::-1]
    out, slips, found = align_to_transmitted(y, a, name)
    assert out == pytest.approx(a, abs=1e-12)
    assert slips == 0
    assert found == lags

@pytest.mark.parametrize("name", ["QPSK", "16QAM"])
@pytest.mark.parametrize("n_slips", [1, 2, 3])
def test_align_counts_phase_slips(name, n_slips):
    b = _bits(name, 16 * SYNC_BLOCK, 1, seed=6)
    a = np.array([map_bits(row, name) for row in b])
    sector = 2 * np.pi / ROTATIONAL_SYMMETRY[name]
    turns = np.zeros(a.shape[1])
    for s in range(n_slips):
        turns[(4 + 3 * s) * SYNC_BLOCK:] += 1
    _, slips, _ = align_to_transmitted(a * np.exp(1j * sector * turns), a, name)
    assert slips == n_slips

@pytest.mark.parametrize("name", ["QPSK", "16QAM"])
@pytest.mark.parametrize("guard", [0, 32])
def test_measure_blind_on_aligned_symbols(name, guard):
    b = _bits(name, 1024, 2, seed=7)
    a = np.array([map_bits(row, name) for row in b])
    m, y = measure_blind(a[::-1] * 1j, b, name, guard)
    assert m.errors == 0 and m.phase_slips == 0
    assert y.shape == (2, 1024 - 2 * guard)
