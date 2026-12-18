import numpy as np
import pytest
from simcopy.kernels.link.fiber.birefringence import random_su2
from simcopy.kernels.rx.dsp import (dispersion_compensation_response, estimate_frequency_offset,
                                    stokes_polarization_demux, modulus_radii, adaptive_equalizer,
                                    blind_phase_search, decision_scale, carrier_recovery,
                                    blind_receiver, _adapt, _axis_distance)
from simcopy.kernels.measurement.coherent import align_to_transmitted
from simcopy.kernels.common.mapping import (BITS_PER_SYMBOL, ROTATIONAL_SYMMETRY, constellation,
                                            map_bits, demap, nearest_points)
from simcopy.kernels.tx.pulse_shaping import raised_cosine_response, shape_pulses
from simcopy.kernels.link.fiber.ssfm import FiberKernelParams, propagate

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
    out = propagate(a, omega, FiberKernelParams(length, beta2, 0.0, 0.0, beta3=beta3), max_step=5e3, max_phase_deg=0.5)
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
    out = propagate(field, omega, FiberKernelParams(length, -2.17e-26, 0.0, 0.0), max_step=5e3, max_phase_deg=0.5)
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
    z, phases, offset = carrier_recovery(3.0 * y, name, test_angles=64, window=21)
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
    y = adaptive_equalizer(x, constellation(name), taps=7, step=1e-3, cma_passes=4, rde_passes=0)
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
    z, offset = blind_receiver(x, name, stokes=stokes, taps=7, step=1e-3, cma_passes=4, rde_passes=0, dd_iterations=4, test_angles=64, window=21)
    assert offset == pytest.approx(0.005, abs=2e-4)
    y, slips, _ = align_to_transmitted(z, a, name)
    assert slips == 0
    bits = np.array([demap(row[64:-64], name) for row in y])
    k = BITS_PER_SYMBOL[name]
    assert np.mean(bits != b[:, 64 * k:(4096 - 64) * k]) < 1e-3

@pytest.mark.parametrize("n", [101, 333])
def test_blind_receiver_needs_even_samples(n):
    with pytest.raises(ValueError):
        blind_receiver(np.zeros((2, n), dtype=complex), "QPSK", taps=7, step=1e-3, cma_passes=4, rde_passes=0, dd_iterations=4, test_angles=64, window=21, stokes=True)

def _adapt_reference(u, w, step, radii2, passes):
    for _ in range(passes):
        for uk in u:
            y = w @ uk
            p = y.real ** 2 + y.imag ** 2
            r = radii2[np.argmin(np.abs(radii2[:, None] - p[None, :]), axis=0)]
            w += (step * (r - p) * y)[:, None] * np.conj(uk)[None, :]
    return w

def _phase_search_reference(y, modulation, test_angles, window):
    y = np.atleast_2d(y)
    sector = 2.0 * np.pi / ROTATIONAL_SYMMETRY[modulation]
    angles = np.arange(test_angles) * sector / test_angles
    kernel = np.ones(min(window, y.shape[1]))
    cost = np.empty((test_angles, y.shape[1]))
    for b, angle in enumerate(angles):
        r = y * np.exp(-1j * angle)
        distance = np.sum(np.abs(r - nearest_points(r, modulation)) ** 2, axis=0)
        cost[b] = np.convolve(distance, kernel, mode="same")
    return np.unwrap(angles[np.argmin(cost, axis=0)], period=sector)

def _received(name, n, n_pol, seed, snr_db=14.0, linewidth=2e-3):
    a, _ = _symbols(name, n, n_pol, seed)
    walk = np.cumsum(np.random.default_rng(seed + 100).normal(0.0, linewidth, n))
    return _awgn(a * np.exp(1j * (0.3 + walk)), snr_db, seed)

@pytest.mark.parametrize("name", ["QPSK", "16QAM", "64QAM"])
@pytest.mark.parametrize("modulus", ["constant", "radius"])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("taps", [1, 7])
@pytest.mark.parametrize("passes", [1, 2])
def test_equalizer_loop_matches_the_reference(name, modulus, n_pol, taps, passes):
    r2, radii2 = modulus_radii(constellation(name))
    radii2 = np.array([r2]) if modulus == "constant" else radii2
    rng = np.random.default_rng(taps + n_pol)
    u = rng.standard_normal((300, n_pol * taps)) + 1j * rng.standard_normal((300, n_pol * taps))
    w = 0.1 * (rng.standard_normal((n_pol, n_pol * taps)) + 1j * rng.standard_normal((n_pol, n_pol * taps)))
    expected = _adapt_reference(u, w.copy(), 1e-3, radii2, passes)
    assert _adapt(u, w.copy(), 1e-3, radii2, passes) == pytest.approx(expected, rel=1e-12, abs=1e-12)

@pytest.mark.parametrize("name", ["BPSK", "QPSK", "16QAM", "64QAM"])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("window", [1, 2, 31, 64, 5000])
@pytest.mark.parametrize("test_angles", [16, 64])
@pytest.mark.parametrize("seed", [0, 1])
def test_blind_phase_search_matches_the_reference(name, n_pol, window, test_angles, seed):
    y = _received(name, 1000, n_pol, seed)
    expected = _phase_search_reference(y, name, test_angles, window)
    assert np.array_equal(blind_phase_search(y, name, test_angles, window), expected)

@pytest.mark.parametrize("name, levels", [("BPSK", 0), ("QPSK", 0), ("16QAM", 4), ("64QAM", 8)])
@pytest.mark.parametrize("scale", [0.5, 1.0, 3.0])
def test_axis_distance_on_points_between_levels(name, levels, scale):
    v = scale * np.linspace(-1.5, 1.5, 61)
    expected = np.abs((v - nearest_points(v + 0j, name)).real) ** 2
    assert [_axis_distance(x, levels) for x in v] == pytest.approx(expected, rel=1e-12, abs=1e-15)
