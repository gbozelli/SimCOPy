import numpy as np
import pytest
from simcopy.core.device import gpu_available
from simcopy.kernels.rx.adc import quantize, resample, sample_and_quantize


@pytest.mark.parametrize("bits", [1, 2, 4, 8])
@pytest.mark.parametrize("full_scale", [0.5, 1.0, 3.0])
def test_quantizer_has_2_to_the_bits_levels(bits, full_scale):
    out = np.unique(quantize(np.linspace(-2 * full_scale, 2 * full_scale, 100_000), bits, full_scale))
    step = 2 * full_scale / 2**bits
    assert out.size == 2**bits
    assert out == pytest.approx(-full_scale + step * (np.arange(2**bits) + 0.5), abs=1e-12)

@pytest.mark.parametrize("bits", [2, 6])
@pytest.mark.parametrize("full_scale", [1.0, 2.5])
def test_error_is_at_most_half_step_inside_range(bits, full_scale):
    x = np.random.default_rng(0).uniform(-full_scale, full_scale * (1 - 1e-12), 10_000)
    step = 2 * full_scale / 2**bits
    assert np.max(np.abs(quantize(x, bits, full_scale) - x)) <= step / 2 + 1e-12

@pytest.mark.parametrize("bits", [3, 8])
@pytest.mark.parametrize("value", [10.0, -10.0, 1e6])
def test_clipping(bits, value):
    step = 2.0 / 2**bits
    assert quantize(np.array([value]), bits, 1.0)[0] == pytest.approx(np.sign(value) * (1 - step / 2))

@pytest.mark.parametrize("bits", [6, 8, 10, 12])
@pytest.mark.parametrize("amplitude", [0.5, 0.9, 0.99])
def test_sqnr_formula_without_clipping(bits, amplitude):
    x = np.random.default_rng(1).uniform(-amplitude, amplitude, 400_000)
    e = quantize(x, bits, 1.0) - x
    rms = np.sqrt(np.mean(x**2))
    sqnr = 10 * np.log10(rms**2 / np.mean(e**2))
    assert sqnr == pytest.approx(6.02 * bits + 4.77 - 20 * np.log10(1.0 / rms), abs=0.1)

@pytest.mark.parametrize("bits", [12, 14])
def test_gaussian_at_four_sigma_is_limited_by_clipping(bits):
    x = np.random.default_rng(1).standard_normal(400_000)
    e = quantize(x, bits, 4.0) - x
    sqnr = 10 * np.log10(np.mean(x**2) / np.mean(e**2))
    assert sqnr < 6.02 * bits + 4.77 - 20 * np.log10(4.0) - 5

@pytest.mark.parametrize("bits", [0, -1])
def test_quantizer_needs_a_bit(bits):
    with pytest.raises(ValueError):
        quantize(np.zeros(4), bits, 1.0)

@pytest.mark.parametrize("decimation, offset", [(1, 0), (2, 0), (2, 1), (8, 3)])
@pytest.mark.parametrize("bits", [None, 0])
def test_sampling_without_quantization(decimation, offset, bits):
    rng = np.random.default_rng(2)
    x = rng.standard_normal((2, 64)) + 1j * rng.standard_normal((2, 64))
    assert np.array_equal(sample_and_quantize(x, decimation, bits, 4.0, offset), x[:, offset::decimation])

@pytest.mark.parametrize("bits", [4, 8])
@pytest.mark.parametrize("scale", [1e-6, 1.0, 1e3])
def test_full_scale_follows_each_component_rms(bits, scale):
    rng = np.random.default_rng(3)
    x = scale * (rng.standard_normal((2, 4096)) + 0.1j * rng.standard_normal((2, 4096)))
    y = sample_and_quantize(x, 1, bits, 4.0)
    for p in range(2):
        for part in (np.real, np.imag):
            rms = np.sqrt(np.mean(part(x[p])**2))
            assert part(y[p]) == pytest.approx(quantize(part(x[p]), bits, 4.0 * rms), rel=1e-12)

@pytest.mark.parametrize("bits", [4, 8])
def test_zero_component_passes_through(bits):
    x = np.vstack([np.linspace(-1, 1, 16)]).astype(complex)
    y = sample_and_quantize(x, 1, bits, 4.0)
    assert np.all(y.imag == 0)

@pytest.mark.parametrize("shape", [(16,), (1, 16)])
def test_one_dimensional_input_becomes_one_row(shape):
    x = np.arange(16, dtype=complex).reshape(shape)
    assert sample_and_quantize(x, 2, None, 4.0).shape == (1, 8)


@pytest.mark.parametrize("n, n_out", [(1024, 384), (1024, 2048), (960, 128), (1000, 1000)])
@pytest.mark.parametrize("tones", [[3], [-5, 11]])
def test_resample_keeps_a_band_limited_signal(n, n_out, tones):
    k = np.arange(n)
    x = sum(np.exp(2j * np.pi * f * k / n) for f in tones)[None, :]
    m = np.arange(n_out)
    expected = sum(np.exp(2j * np.pi * f * m / n_out) for f in tones)[None, :]
    assert resample(x, n_out) == pytest.approx(expected, abs=1e-10)


@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("factor", [2, 3])
def test_resample_up_and_back_returns_the_signal(n_pol, factor):
    rng = np.random.default_rng(0)
    x = rng.standard_normal((n_pol, 512)) + 1j * rng.standard_normal((n_pol, 512))
    assert resample(resample(x, factor * 512), 512) == pytest.approx(x, abs=1e-10)



@pytest.mark.skipif(not gpu_available(), reason="sem GPU CUDA ou sem CuPy")
@pytest.mark.parametrize("n, n_out", [(1024, 384), (1024, 2048), (960, 128), (1000, 1000)])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("seed", [0, 1])
def test_resample_on_the_gpu_matches_the_cpu(n, n_out, n_pol, seed):
    rng = np.random.default_rng(seed)
    x = rng.standard_normal((n_pol, n)) + 1j * rng.standard_normal((n_pol, n))
    got = resample(x, n_out, "gpu")
    assert isinstance(got, np.ndarray)
    assert got.shape == (n_pol, n_out)
    assert got == pytest.approx(resample(x, n_out), abs=1e-13)
