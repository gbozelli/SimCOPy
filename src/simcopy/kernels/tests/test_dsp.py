import numpy as np
import pytest
from simcopy.kernels.birefringence import random_su2
from simcopy.kernels.dsp import (dispersion_compensation_response, estimate_frequency_offset,
                                 timing_and_frequency, carrier_and_polarization, least_squares_equalizer,
                                 data_aided_receiver, stokes_polarization_demux, modulus_radii,
                                 adaptive_equalizer, blind_phase_search, decision_scale, carrier_recovery,
                                 blind_receiver)
from simcopy.kernels.demodulation import align_to_transmitted
from simcopy.kernels.mapping import BITS_PER_SYMBOL, ROTATIONAL_SYMMETRY, constellation, map_bits, demap
from simcopy.kernels.pulse_shaping import raised_cosine_response, shape_pulses
from simcopy.kernels.ssfm import FiberKernelParams, propagate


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

def _phase_error(est, true, sector):
    return np.abs(np.angle(np.exp(1j * (est - true) * 2 * np.pi / sector))) * sector / (2 * np.pi)

@pytest.mark.parametrize("length", [10e3, 80e3])
@pytest.mark.parametrize("beta2, beta3", [(-2.17e-26, 0.0), (-2.17e-26, 1.3e-40), (1e-26, -1e-40)])
def test_dispersion_compensation_inverts_fiber(length, beta2, beta3):
    n, fs = 1024, 256e9
    omega = 2 * np.pi * np.fft.fftfreq(n, 1 / fs)
    a = _shaped(_symbols("QPSK", n // 8, 1)[0], 8)
    out = propagate(a, omega, FiberKernelParams(length, beta2, 0.0, 0.0, beta3=beta3))
    h = dispersion_compensation_response(np.fft.fftfreq(n, 1 / fs), beta2 * length, 0.0, beta3 * length)
    assert np.fft.ifft(np.fft.fft(out) * h) == pytest.approx(a, abs=1e-9)

@pytest.mark.parametrize("offset", [-75e9, 30e9])
@pytest.mark.parametrize("length", [20e3, 80e3])
def test_dispersion_compensation_with_channel_offset(offset, length):
    n, fs = 2048, 512e9
    t = np.arange(n) / fs
    omega = 2 * np.pi * np.fft.fftfreq(n, 1 / fs)
    a = _shaped(_symbols("QPSK", n // 16, 1)[0], 16)
    field = a * np.exp(-2j * np.pi * offset * t)
    out = propagate(field, omega, FiberKernelParams(length, -2.17e-26, 0.0, 0.0))
    mixed = out * np.exp(2j * np.pi * offset * t)
    h = dispersion_compensation_response(np.fft.fftfreq(n, 1 / fs), -2.17e-26 * length, offset)
    assert np.fft.ifft(np.fft.fft(mixed) * h) == pytest.approx(a, abs=1e-9)

@pytest.mark.parametrize("name", ["QPSK", "16QAM"])
@pytest.mark.parametrize("df", [0.0, 0.01, -0.07, 0.11])
def test_fourth_power_frequency_offset(name, df):
    a, _ = _symbols(name, 8192, seed=1)
    y = _awgn(a * np.exp(2j * np.pi * df * np.arange(8192)), 20.0, 2)
    assert estimate_frequency_offset(y, 1.0, 1 / 8) == pytest.approx(df, abs=1e-4)

@pytest.mark.parametrize("fs", [1.0, 64e9])
def test_frequency_offset_scales_with_sampling_rate(fs):
    a, _ = _symbols("QPSK", 4096, 1, seed=3)
    y = a * np.exp(2j * np.pi * 0.03 * np.arange(4096))
    assert estimate_frequency_offset(y, fs, fs / 8) == pytest.approx(0.03 * fs, rel=1e-3)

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
    y, delay = data_aided_receiver(x, a, sps, 32)
    assert delay == 5
    bits = np.array([demap(row, name) for row in y])
    k = BITS_PER_SYMBOL[name]
    assert np.array_equal(bits, b[:, 32 * k:(2048 - 32) * k])

@pytest.mark.parametrize("sps", [3, 5])
def test_data_aided_receiver_needs_even_sps(sps):
    with pytest.raises(ValueError):
        data_aided_receiver(np.zeros((2, 2048 * sps)), np.zeros((2, 2048)), sps, 0)

@pytest.mark.xfail(strict=True)
@pytest.mark.parametrize("seed", [0, 1, 2, 3])
def test_stokes_demux_separates_polarizations(seed):
    a, _ = _symbols("QPSK", 20_000, seed=seed)
    y = stokes_polarization_demux(random_su2(np.random.default_rng(seed)) @ a)
    c = np.abs(y @ a.conj().T) / (2 * a.shape[1])
    assert min(c[0, 1] + c[1, 0], c[0, 0] + c[1, 1]) < 0.05

@pytest.mark.parametrize("seed", [0, 1])
def test_stokes_demux_is_unitary(seed):
    a, _ = _symbols("16QAM", 4096, seed=seed)
    x = random_su2(np.random.default_rng(seed)) @ a
    y = stokes_polarization_demux(x)
    assert np.sum(np.abs(y)**2, axis=0) == pytest.approx(np.sum(np.abs(x)**2, axis=0), rel=1e-12)

@pytest.mark.parametrize("n_pol", [1, 3])
def test_stokes_demux_needs_two_polarizations(n_pol):
    with pytest.raises(ValueError):
        stokes_polarization_demux(np.zeros((n_pol, 16)))

@pytest.mark.parametrize("name, r2, radii", [
    ("QPSK", 1.0, [1.0]), ("BPSK", 1.0, [1.0]), ("16QAM", 1.32, [0.2, 1.0, 1.8]),
])
def test_modulus_radii(name, r2, radii):
    got_r2, got_radii = modulus_radii(constellation(name))
    assert got_r2 == pytest.approx(r2, abs=1e-12)
    assert got_radii == pytest.approx(radii, abs=1e-9)

@pytest.mark.parametrize("scale", [1e-3, 1.0, 40.0])
def test_modulus_radii_ignore_scale(scale):
    assert modulus_radii(scale * constellation("16QAM"))[0] == pytest.approx(1.32, abs=1e-12)

@pytest.mark.parametrize("name", ["QPSK", "16QAM"])
@pytest.mark.parametrize("theta", [0.0, 0.2, 0.7])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_blind_phase_search_constant_phase(name, theta, n_pol):
    a, _ = _symbols(name, 2000, n_pol, seed=4)
    y = _awgn(a * np.exp(1j * theta), 20.0, 5)
    phi = blind_phase_search(y if n_pol == 2 else y[0], name, 64, 41)
    sector = 2 * np.pi / ROTATIONAL_SYMMETRY[name]
    assert np.max(_phase_error(phi[100:-100], theta, sector)) < 2 * sector / 64 + 0.02

@pytest.mark.parametrize("name", ["QPSK", "16QAM", "64QAM"])
@pytest.mark.parametrize("scale", [0.85, 1.0, 1.2])
def test_decision_scale_near_the_constellation(name, scale):
    a, _ = _symbols(name, 4000, 1, seed=6)
    y = _awgn(a[0], 30.0, 7)
    assert np.abs(decision_scale(scale * y, name) - y) == pytest.approx(np.zeros(4000), abs=0.02)

@pytest.mark.parametrize("scale", [1e-4, 30.0])
def test_decision_scale_of_qpsk_from_any_scale(scale):
    a, _ = _symbols("QPSK", 4000, 1, seed=6)
    y = _awgn(a[0], 25.0, 7)
    assert decision_scale(scale * y, "QPSK") == pytest.approx(decision_scale(y, "QPSK"), rel=1e-9)

@pytest.mark.parametrize("name", ["QPSK", "16QAM"])
@pytest.mark.parametrize("df", [0.0, 0.003, -0.02])
@pytest.mark.parametrize("seed", [0, 1])
def test_carrier_recovery(name, df, seed):
    a, _ = _symbols(name, 8192, seed=seed)
    k = np.arange(8192)
    y = _awgn(a * np.exp(2j * np.pi * df * k + 0.5j), 20.0, seed)
    z, phases, offset = carrier_recovery(3.0 * y, name)
    assert offset == pytest.approx(df, abs=2e-4)
    sector = 2 * np.pi / ROTATIONAL_SYMMETRY[name]
    for p in range(2):
        turn = np.round(np.angle(np.mean(z[p, 200:-200] * np.conj(a[p, 200:-200]))) / sector)
        aligned = z[p] * np.exp(-1j * turn * sector)
        assert np.mean(demap(aligned[200:-200], name) != demap(a[p, 200:-200], name)) < 1e-3

@pytest.mark.parametrize("name", ["QPSK", "16QAM"])
@pytest.mark.parametrize("seed", [0, 1])
def test_adaptive_equalizer_normalizes_power(name, seed):
    a, _ = _symbols(name, 1024, seed=seed)
    x = 5.0 * (random_su2(np.random.default_rng(seed)) @ _shaped(a, 2))
    y = adaptive_equalizer(x, constellation(name))
    assert y.shape == (2, 1024)
    assert np.mean(np.abs(y)**2, axis=1) == pytest.approx([1.0, 1.0], rel=1e-12)

@pytest.mark.parametrize("name", ["QPSK", "16QAM"])
@pytest.mark.parametrize("seed", [0, 1])
@pytest.mark.parametrize("stokes", [True, False])
def test_blind_receiver_end_to_end(name, seed, stokes):
    a, b = _symbols(name, 4096, seed=seed)
    x = random_su2(np.random.default_rng(seed + 20)) @ _shaped(a, 2)
    t = np.arange(x.shape[1]) / 2
    x = _awgn(x * np.exp(2j * np.pi * 0.005 * t + 1.1j), 22.0, seed)
    z, offset = blind_receiver(x, name, stokes=stokes)
    assert offset == pytest.approx(0.005, abs=2e-4)
    y, slips, _ = align_to_transmitted(z, a, name)
    assert slips == 0
    bits = np.array([demap(row[64:-64], name) for row in y])
    k = BITS_PER_SYMBOL[name]
    assert np.mean(bits != b[:, 64 * k:(4096 - 64) * k]) < 1e-3

@pytest.mark.parametrize("n", [101, 333])
def test_blind_receiver_needs_even_samples(n):
    with pytest.raises(ValueError):
        blind_receiver(np.zeros((2, n), dtype=complex), "QPSK")
