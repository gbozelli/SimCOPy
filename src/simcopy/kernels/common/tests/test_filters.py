import numpy as np
import pytest
from simcopy.core.device import gpu_available
from simcopy.kernels.common.filters import lowpass_response, noise_bandwidth, apply_response

KINDS = ["bessel"]


@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("order", [1, 2, 4, 5])
@pytest.mark.parametrize("bandwidth", [1e9, 7.5e9, 35e9])
def test_minus_3db_at_bandwidth(kind, order, bandwidth):
    h = lowpass_response(np.array([0.0, bandwidth, -bandwidth]), bandwidth, kind, order)
    assert np.abs(h[0]) == pytest.approx(1.0, abs=1e-12)
    assert np.abs(h[1:])**2 == pytest.approx([0.5, 0.5], abs=1e-9)

@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("order", [1, 3, 5])
def test_magnitude_falls_monotonically(kind, order):
    f = np.linspace(0, 100e9, 400)
    mag = np.abs(lowpass_response(f, 10e9, kind, order))
    assert np.all(np.diff(mag) <= 1e-12)

@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("order", [2, 4])
def test_response_is_hermitian(kind, order):
    f = np.fft.fftfreq(255, 1 / 255e9)
    h = lowpass_response(f, 20e9, kind, order)
    assert h[1:] == pytest.approx(np.conj(h[1:][::-1]), abs=1e-12)

@pytest.mark.parametrize("bandwidth", [5e9, 10e9])
def test_first_order_noise_bandwidth(bandwidth):
    f = np.fft.fftfreq(2**20, 1 / 20e12)
    h = lowpass_response(f, bandwidth, "bessel", 1)
    assert noise_bandwidth(h, f) == pytest.approx(bandwidth * np.pi / 2, rel=2e-3)

@pytest.mark.parametrize("n", [4096, 1000])
@pytest.mark.parametrize("bandwidth", [5e9, 10e9])
def test_first_order_bessel_is_single_pole(n, bandwidth):
    f = np.fft.fftfreq(n, 1 / 1e12)
    h = lowpass_response(f, bandwidth, "bessel", 1)
    assert h == pytest.approx(1 / (1 + 1j * f / bandwidth), abs=1e-12)

@pytest.mark.parametrize("bandwidth", [1e9, 50e9])
def test_noise_bandwidth_of_flat_response_is_half_the_grid(bandwidth):
    f = np.fft.fftfreq(1000, 1 / 1e12)
    assert noise_bandwidth(np.ones(1000), f) == pytest.approx(0.5e12, rel=1e-12)

@pytest.mark.parametrize("kind", ["butterworth", "chebyshev", "Bessel", ""])
def test_unknown_filter_is_refused(kind):
    with pytest.raises(ValueError):
        lowpass_response(np.zeros(4), 1e9, kind, 2)

@pytest.mark.parametrize("seed", [0, 1])
@pytest.mark.parametrize("n", [64, 1000])
def test_apply_unit_response_is_identity(seed, n):
    x = np.random.default_rng(seed).standard_normal(n)
    assert apply_response(x, np.ones(n)) == pytest.approx(x, abs=1e-12)

@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("order", [2, 4])
def test_apply_response_keeps_dc_and_cuts_high_tone(kind, order):
    n, fs = 4096, 1e12
    t = np.arange(n) / fs
    f = np.fft.fftfreq(n, 1 / fs)
    h = lowpass_response(f, 5e9, kind, order)
    low = apply_response(np.full(n, 2.0), h)
    high = apply_response(np.cos(2 * np.pi * (200 * fs / n) * t), h)
    assert low == pytest.approx(np.full(n, 2.0), abs=1e-12)
    assert np.max(np.abs(high)) < 0.05



gpu = pytest.mark.skipif(not gpu_available(), reason="sem GPU CUDA ou sem CuPy")


@gpu
@pytest.mark.parametrize("order", [1, 4])
@pytest.mark.parametrize("n", [1000, 2**14])
@pytest.mark.parametrize("seed", [0, 1])
def test_response_on_the_gpu_matches_the_cpu(order, n, seed):
    f = np.fft.fftfreq(n, 1 / 256e9)
    h = lowpass_response(f, 20e9, "bessel", order)
    x = np.random.default_rng(seed).standard_normal(n)
    got = apply_response(x, h, "gpu")
    assert isinstance(got, np.ndarray)
    assert got.dtype == np.float64
    assert got == pytest.approx(apply_response(x, h), abs=1e-13 * float(np.max(np.abs(x))))
