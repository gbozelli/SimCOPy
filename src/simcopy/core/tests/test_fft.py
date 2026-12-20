import sys
import numpy as np
import pytest
import scipy.fft
from simcopy.core.fft import CpuFFT


def field(n_pol, n, seed, dtype):
    rng = np.random.default_rng(seed)
    return (rng.standard_normal((n_pol, n)) + 1j * rng.standard_normal((n_pol, n))).astype(dtype)


DTYPES = {"double": np.complex128, "single": np.complex64}
REFERENCE = {"double": np.fft, "single": scipy.fft}
mkl = pytest.mark.skipif(not __import__("importlib").util.find_spec("mkl_fft"),
                         reason="sem mkl_fft")


@pytest.mark.parametrize("precision", ["double", "single"])
@pytest.mark.parametrize("threads", [1, 2, 3, 8])
@pytest.mark.parametrize("n_pol, n", [(1, 64), (2, 64), (2, 1000), (3, 4096), (2, 2**15)])
@pytest.mark.parametrize("seed", [0, 1])
def test_numpy_is_the_same_bit_for_bit_with_any_threads(precision, threads, n_pol, n, seed):
    x = field(n_pol, n, seed, DTYPES[precision])
    with CpuFFT("numpy", precision, threads) as f:
        X, y = f.fft(x, axis=-1), f.ifft(x, axis=-1)
    assert np.array_equal(X, REFERENCE[precision].fft(x, axis=-1))
    assert np.array_equal(y, REFERENCE[precision].ifft(x, axis=-1))


@pytest.mark.parametrize("precision", ["double", "single"])
@pytest.mark.parametrize("threads", [1, 2])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_transform_keeps_the_precision(precision, threads, n_pol):
    x = field(n_pol, 256, 3, DTYPES[precision])
    with CpuFFT("numpy", precision, threads) as f:
        assert f.fft(x).dtype == DTYPES[precision]
        assert f.ifft(f.fft(x)).dtype == DTYPES[precision]


@pytest.mark.parametrize("threads", [1, 2, 4])
@pytest.mark.parametrize("n_pol, n", [(1, 128), (2, 1000), (2, 2**14)])
def test_inverse_undoes_the_transform(threads, n_pol, n):
    x = field(n_pol, n, 5, np.complex128)
    with CpuFFT("numpy", "double", threads) as f:
        assert f.ifft(f.fft(x)) == pytest.approx(x, abs=1e-12)


@pytest.mark.parametrize("threads", [1, 2])
@pytest.mark.parametrize("shape, axis", [((2, 64), 0), ((2, 3, 64), -1), ((64,), -1)])
def test_other_shapes_and_axes_go_whole(threads, shape, axis):
    x = np.random.default_rng(2).standard_normal(shape) + 0j
    with CpuFFT("numpy", "double", threads) as f:
        assert np.array_equal(f.fft(x, axis=axis), np.fft.fft(x, axis=axis))


@pytest.mark.parametrize("backend", ["fftw", "scipy", "MKL", ""])
@pytest.mark.parametrize("precision", ["double", "single"])
def test_unknown_backend_is_refused(backend, precision):
    with pytest.raises(ValueError, match="fft"):
        CpuFFT(backend, precision)


@pytest.mark.parametrize("threads", [0, -1])
@pytest.mark.parametrize("backend", ["numpy", "mkl"])
def test_threads_below_one_are_refused(threads, backend):
    with pytest.raises(ValueError, match="threads"):
        CpuFFT(backend, "double", threads)


@pytest.mark.parametrize("precision", ["double", "single"])
@pytest.mark.parametrize("threads", [1, 2])
def test_missing_mkl_says_how_to_install(monkeypatch, precision, threads):
    monkeypatch.setitem(sys.modules, "mkl_fft", None)
    with pytest.raises(ImportError, match="pip install mkl_fft"):
        CpuFFT("mkl", precision, threads)


@pytest.mark.parametrize("threads", [1, 2])
def test_closing_twice_is_harmless(threads):
    f = CpuFFT("numpy", "double", threads)
    f.close()
    f.close()
    assert np.array_equal(f.fft(np.ones((2, 8), complex)), np.fft.fft(np.ones((2, 8), complex)))


@mkl
@pytest.mark.parametrize("precision, rel", [("double", 1e-13), ("single", 1e-5)])
@pytest.mark.parametrize("n_pol, n", [(1, 1000), (2, 2**12), (2, 2**16)])
@pytest.mark.parametrize("threads", [1, 4])
def test_mkl_matches_numpy_up_to_rounding(precision, rel, n_pol, n, threads):
    x = field(n_pol, n, 7, DTYPES[precision])
    with CpuFFT("mkl", precision, threads) as f:
        X = f.fft(x)
        assert X.dtype == DTYPES[precision]
        assert X == pytest.approx(REFERENCE[precision].fft(x, axis=-1),
                                  abs=rel * float(np.max(np.abs(X))))
        assert f.ifft(X) == pytest.approx(x, abs=10 * rel * float(np.max(np.abs(x))))
