import numpy as np
import pytest
from simcopy.kernels.link.fiber.birefringence import random_su2
from simcopy.kernels.measurement.data_aided import (timing_and_frequency, carrier_and_polarization,
                                                    least_squares_equalizer, data_aided_receiver)
from simcopy.kernels.common.mapping import BITS_PER_SYMBOL, map_bits, demap
from simcopy.kernels.tx.pulse_shaping import raised_cosine_response, shape_pulses


def _symbols(name, n, n_pol=2, seed=0):
    rng = np.random.default_rng(seed)
    b = rng.integers(0, 2, (n_pol, n * BITS_PER_SYMBOL[name]))
    return np.array([map_bits(row, name) for row in b]), b

def _shaped(a, sps, rolloff=0.2):
    f = np.fft.fftfreq(a.shape[1] * sps, 1 / sps)
    h = raised_cosine_response(f, 1.0, rolloff)
    return np.array([shape_pulses(row, sps, h) for row in a])

def _awgn(x, snr_db, seed):
    rng = np.random.default_rng(seed)
    s2 = np.mean(np.abs(x)**2) / 10**(snr_db / 10)
    return x + np.sqrt(s2 / 2) * (rng.standard_normal(x.shape) + 1j * rng.standard_normal(x.shape))

@pytest.mark.parametrize("name", ["QPSK", "16QAM"])
@pytest.mark.parametrize("delay", [0, 7, -13])
@pytest.mark.parametrize("df", [0.0, 0.02, -0.15])
@pytest.mark.parametrize("seed", [0, 1])
def test_timing_and_frequency(name, delay, df, seed):
    sps = 4
    a, _ = _symbols(name, 1024, seed=seed)
    x = random_su2(np.random.default_rng(seed)) @ _shaped(a, sps)
    t = np.arange(x.shape[1]) / sps
    x = np.roll(x * np.exp(2j * np.pi * df * t + 0.9j), delay, axis=1)
    d, rotation = timing_and_frequency(x, a, sps, 16, 1024 - 16)
    assert d == delay
    assert rotation == pytest.approx(2 * np.pi * df, abs=1e-6)

@pytest.mark.parametrize("name", ["QPSK", "16QAM"])
@pytest.mark.parametrize("seed", [0, 1, 2])
def test_carrier_and_polarization_reconstructs_channel(name, seed):
    a, _ = _symbols(name, 2048, seed=seed)
    h = random_su2(np.random.default_rng(seed))
    phi = 0.3 * np.sin(2 * np.pi * np.arange(2048) / 900) + 1.0
    r = _awgn(np.exp(1j * phi) * (h @ a), 25.0, seed)
    phi_est, h_est = carrier_and_polarization(r, a, 64, 21)
    y = np.linalg.solve(h_est, r * np.exp(-1j * phi_est))
    assert np.sqrt(np.mean(np.abs(y - a)**2) / np.mean(np.abs(a)**2)) < 0.08

@pytest.mark.parametrize("taps", [5, 7, 11])
@pytest.mark.parametrize("seed", [0, 1])
def test_least_squares_equalizer_removes_isi(taps, seed):
    a, _ = _symbols("QPSK", 2048, seed=seed)
    x = _shaped(a, 2)
    isi = np.array([[1.0, 0.25j], [0.1, 0.9]])
    u = isi @ x + 0.2 * np.roll(isi @ x, 1, axis=1)
    y = least_squares_equalizer(u, a, taps)
    assert np.sqrt(np.mean(np.abs(y - a)**2) / np.mean(np.abs(a)**2)) < 0.05

@pytest.mark.parametrize("taps", [0, 4])
def test_least_squares_equalizer_needs_odd_taps(taps):
    with pytest.raises(ValueError):
        least_squares_equalizer(np.zeros((2, 8)), np.zeros((2, 4)), taps)

@pytest.mark.parametrize("name", ["QPSK", "16QAM"])
@pytest.mark.parametrize("sps", [2, 4])
@pytest.mark.parametrize("seed", [0, 1])
def test_data_aided_receiver_end_to_end(name, sps, seed):
    a, b = _symbols(name, 2048, seed=seed)
    x = random_su2(np.random.default_rng(seed + 10)) @ _shaped(a, sps)
    t = np.arange(x.shape[1]) / sps
    x = _awgn(np.roll(x * np.exp(2j * np.pi * 0.01 * t + 0.4j), 5, axis=1), 22.0, seed)
    y, delay = data_aided_receiver(x, a, sps, 32, taps=7, phase_window=21, block_length=64)
    assert delay == 5
    bits = np.array([demap(row, name) for row in y])
    k = BITS_PER_SYMBOL[name]
    assert np.array_equal(bits, b[:, 32 * k:(2048 - 32) * k])

@pytest.mark.parametrize("sps", [3, 5])
def test_data_aided_receiver_needs_even_sps(sps):
    with pytest.raises(ValueError):
        data_aided_receiver(np.zeros((2, 2048 * sps)), np.zeros((2, 2048)), sps, 0, taps=7, phase_window=21, block_length=64)
