import numpy as np
import pytest
from simcopy.kernels.tx.pulse_shaping import (raised_cosine_response, root_raised_cosine_response,
                                              shape_pulses)


@pytest.mark.parametrize("rolloff", [0.0, 0.1, 0.35, 1.0])
@pytest.mark.parametrize("rs", [10e9, 64e9])
def test_raised_cosine_key_points(rolloff, rs):
    f = np.array([0.0, 0.5 * rs * (1 - rolloff), 0.5 * rs, -0.5 * rs, 0.5 * rs * (1 + rolloff) * 1.0001])
    h = raised_cosine_response(f, rs, rolloff)
    assert h[0] == 1.0
    assert h[1] == (0.5 if rolloff == 0 else 1.0)
    assert h[2:4] == pytest.approx([0.5, 0.5], abs=1e-12)
    assert h[4] == 0.0

@pytest.mark.parametrize("rolloff", [0.05, 0.2, 0.5, 1.0])
@pytest.mark.parametrize("rs", [10e9, 32e9])
def test_nyquist_criterion(rolloff, rs):
    f = np.linspace(-0.5 * rs, 0.5 * rs, 501)
    total = sum(raised_cosine_response(f - k * rs, rs, rolloff) for k in range(-2, 3))
    assert total == pytest.approx(np.ones_like(f), abs=1e-12)

@pytest.mark.parametrize("rolloff", [0.0, 0.1, 0.7])
def test_root_squared_is_raised_cosine(rolloff):
    f = np.linspace(-40e9, 40e9, 801)
    assert root_raised_cosine_response(f, 32e9, rolloff)**2 == \
        pytest.approx(raised_cosine_response(f, 32e9, rolloff), abs=1e-12)

@pytest.mark.parametrize("rolloff", [-0.1, 1.01])
def test_rolloff_out_of_range(rolloff):
    with pytest.raises(ValueError):
        raised_cosine_response(np.zeros(3), 10e9, rolloff)

@pytest.mark.parametrize("sps", [2, 4, 16])
@pytest.mark.parametrize("rolloff", [0.1, 0.5, 1.0])
@pytest.mark.parametrize("n_sym", [64, 256])
def test_signal_equals_symbol_at_symbol_centers(sps, rolloff, n_sym):
    rng = np.random.default_rng(sps)
    a = rng.choice([-3, -1, 1, 3], n_sym) + 1j * rng.choice([-3, -1, 1, 3], n_sym)
    rs = 1.0
    f = np.fft.fftfreq(n_sym * sps, 1 / (sps * rs))
    x = shape_pulses(a, sps, raised_cosine_response(f, rs, rolloff))
    assert x[::sps] == pytest.approx(a, abs=1e-12)

@pytest.mark.parametrize("sps", [4, 8])
@pytest.mark.parametrize("rolloff", [0.1, 0.5])
def test_spectrum_is_band_limited(sps, rolloff):
    a = np.random.default_rng(0).standard_normal(256) + 0j
    f = np.fft.fftfreq(256 * sps, 1 / sps)
    x = shape_pulses(a, sps, raised_cosine_response(f, 1.0, rolloff))
    outside = np.abs(f) > 0.5 * (1 + rolloff) * 1.0001
    assert np.max(np.abs(np.fft.fft(x)[outside])) < 1e-9

@pytest.mark.parametrize("sps", [2, 4])
@pytest.mark.parametrize("rolloff", [0.1, 0.3])
def test_root_raised_cosine_with_matched_filter_is_nyquist(sps, rolloff):
    a = np.random.default_rng(1).choice([-1, 1], 128) + 0j
    f = np.fft.fftfreq(128 * sps, 1 / sps)
    h = root_raised_cosine_response(f, 1.0, rolloff)
    x = shape_pulses(a, sps, h)
    y = np.fft.ifft(np.fft.fft(x) * h)
    assert y[::sps] == pytest.approx(a, abs=1e-12)

@pytest.mark.parametrize("size", [100, 129])
def test_response_size_must_match(size):
    with pytest.raises(ValueError):
        shape_pulses(np.ones(32), 4, np.ones(size))
