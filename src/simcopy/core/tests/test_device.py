import numpy as np
import pytest
from simcopy.core.device import (DEVICES, array_module, filter_in_frequency, gpu_available,
                                 to_host)

gpu = pytest.mark.skipif(not gpu_available(), reason="sem GPU CUDA ou sem CuPy")


@pytest.mark.parametrize("shape", [(4,), (2, 8)])
def test_cpu_is_numpy(shape):
    xp = array_module("cpu")
    assert xp is np
    assert isinstance(xp.zeros(shape), np.ndarray)


@pytest.mark.parametrize("device", ["CPU", "cuda", "", "gpu0"])
def test_unknown_device_is_refused(device):
    with pytest.raises(ValueError, match="device"):
        array_module(device)


@pytest.mark.parametrize("dtype", [np.complex64, np.complex128, np.float64])
@pytest.mark.parametrize("shape", [(3,), (2, 5)])
def test_to_host_keeps_a_numpy_array(dtype, shape):
    x = np.ones(shape, dtype=dtype)
    assert to_host(x) is x


def test_devices_are_cpu_and_gpu():
    assert DEVICES == ("cpu", "gpu")


@gpu
@pytest.mark.parametrize("dtype", [np.complex64, np.complex128])
@pytest.mark.parametrize("shape", [(16,), (2, 1024)])
def test_gpu_round_trip_keeps_values_and_dtype(dtype, shape):
    xp = array_module("gpu")
    x = (np.arange(np.prod(shape)).reshape(shape) * (1 + 2j)).astype(dtype)
    back = to_host(xp.asarray(x))
    assert isinstance(back, np.ndarray)
    assert back.dtype == dtype
    np.testing.assert_array_equal(back, x)


@gpu
@pytest.mark.parametrize("dtype, tolerance", [(np.complex64, 1e-5), (np.complex128, 1e-12)])
@pytest.mark.parametrize("n", [256, 4096])
def test_gpu_fft_matches_numpy(dtype, tolerance, n):
    xp = array_module("gpu")
    x = np.random.default_rng(n).standard_normal((2, n)).astype(dtype)
    expected = np.fft.fft(x, axis=-1)
    got = to_host(xp.fft.fft(xp.asarray(x), axis=-1))
    assert np.linalg.norm(got - expected) / np.linalg.norm(expected) < tolerance


def signal_and_response(shape, real, seed):
    rng = np.random.default_rng(seed)
    x = rng.standard_normal(shape)
    if not real:
        x = x + 1j * rng.standard_normal(shape)
    h = np.exp(1j * rng.uniform(-np.pi, np.pi, shape[-1])) * rng.uniform(0.0, 1.0, shape[-1])
    return x, h


@pytest.mark.parametrize("shape, axis", [((1000,), -1), ((2, 1024), -1), ((2, 1024), 1),
                                         ((3, 4096), -1)])
@pytest.mark.parametrize("real", [True, False])
@pytest.mark.parametrize("seed", [0, 1])
def test_filter_on_the_cpu_is_the_numpy_expression(shape, axis, real, seed):
    x, h = signal_and_response(shape, real, seed)
    expected = np.fft.ifft(np.fft.fft(x, axis=axis) * h, axis=axis)
    assert np.array_equal(filter_in_frequency(x, h, "cpu", axis=axis), expected)


@pytest.mark.parametrize("device", ["CPU", "cuda", ""])
@pytest.mark.parametrize("shape", [(64,), (2, 64)])
def test_filter_refuses_an_unknown_device(device, shape):
    x, h = signal_and_response(shape, False, 0)
    with pytest.raises(ValueError, match="device"):
        filter_in_frequency(x, h, device)


@gpu
@pytest.mark.parametrize("shape, axis", [((1000,), -1), ((2, 1024), -1), ((2, 1024), 1),
                                         ((2, 2**16), 1)])
@pytest.mark.parametrize("real", [True, False])
@pytest.mark.parametrize("seed", [0, 1])
def test_filter_on_the_gpu_matches_the_cpu(shape, axis, real, seed):
    x, h = signal_and_response(shape, real, seed)
    got = filter_in_frequency(x, h, "gpu", axis=axis)
    expected = filter_in_frequency(x, h, "cpu", axis=axis)
    assert isinstance(got, np.ndarray)
    assert got.dtype == expected.dtype
    assert got == pytest.approx(expected, abs=1e-13 * float(np.max(np.abs(expected))))
