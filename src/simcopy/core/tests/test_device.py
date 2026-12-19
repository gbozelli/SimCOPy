import numpy as np
import pytest
from simcopy.core.device import DEVICES, array_module, gpu_available, to_host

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
