import numpy as np
import pytest
from simcopy.core.device import gpu_available
from simcopy.kernels.link.wdm import (frequency_shift, multiplex, bandpass_response,
                                      apply_optical_filter)

N, FS = 1024, 1.024e12
T = np.arange(N) / FS
OPTICAL = -np.fft.fftfreq(N, 1 / FS)


def _peak(field):
    return OPTICAL[np.argmax(np.sum(np.abs(np.fft.fft(np.atleast_2d(field), axis=-1))**2, axis=0))]

@pytest.mark.parametrize("shift", [0.0, 50e9, -75e9, 150e9])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_shift_moves_tone_to_optical_frequency(shift, n_pol):
    field = np.ones((n_pol, N), dtype=complex)
    assert _peak(frequency_shift(field, shift, T)) == pytest.approx(shift, abs=1e-3)

@pytest.mark.parametrize("shift", [10e9, -37e9])
def test_shift_keeps_power(shift):
    rng = np.random.default_rng(0)
    a = rng.standard_normal((2, N)) + 1j * rng.standard_normal((2, N))
    assert np.abs(frequency_shift(a, shift, T))**2 == pytest.approx(np.abs(a)**2, rel=1e-12)

@pytest.mark.parametrize("shifts", [[-75e9, 0.0, 75e9], [-50e9, 50e9], [100e9]])
def test_multiplex_is_sum_of_shifted_fields(shifts):
    rng = np.random.default_rng(1)
    fields = [rng.standard_normal((2, N)) + 1j * rng.standard_normal((2, N)) for _ in shifts]
    expected = sum(f * np.exp(-2j * np.pi * s * T) for f, s in zip(fields, shifts))
    assert multiplex(fields, shifts, T) == pytest.approx(expected, abs=1e-12)

@pytest.mark.parametrize("center", [0.0, 75e9, -150e9])
@pytest.mark.parametrize("bandwidth", [50e9, 100e9])
def test_rectangular_passband(center, bandwidth):
    f = center + np.array([-bandwidth / 2, -0.49 * bandwidth, 0.0, 0.49 * bandwidth,
                           bandwidth / 2, 0.51 * bandwidth, -0.51 * bandwidth])
    assert bandpass_response(f, center, bandwidth, "rectangular").tolist() == [1, 1, 1, 1, 0, 0, 0]

@pytest.mark.parametrize("order", [1, 2, 4])
@pytest.mark.parametrize("center", [0.0, 75e9])
@pytest.mark.parametrize("bandwidth", [40e9, 100e9])
def test_supergaussian_is_3db_at_edges(order, center, bandwidth):
    h = bandpass_response(center + np.array([-bandwidth / 2, 0.0, bandwidth / 2]), center, bandwidth,
                          "supergaussian", order)
    assert h**2 == pytest.approx([0.5, 1.0, 0.5], abs=1e-12)

@pytest.mark.parametrize("order", [1, 2, 4])
def test_higher_order_is_flatter_and_steeper(order):
    f = np.array([0.25, 0.75]) * 50e9
    h = bandpass_response(f, 0.0, 50e9, "supergaussian", order)
    h_next = bandpass_response(f, 0.0, 50e9, "supergaussian", order + 1)
    assert h_next[0] > h[0]
    assert h_next[1] < h[1]

@pytest.mark.parametrize("kind", ["gaussian", "bessel", ""])
def test_unknown_optical_filter_is_refused(kind):
    with pytest.raises(ValueError):
        bandpass_response(np.zeros(4), 0.0, 50e9, kind)

@pytest.mark.parametrize("keep", [0, 1, 2])
@pytest.mark.parametrize("kind", ["rectangular", "supergaussian"])
def test_demux_filter_selects_one_channel(keep, kind):
    shifts = [-150e9, 0.0, 150e9]
    tones = [np.full((2, N), a, dtype=complex) for a in (1.0, 2.0, 3.0)]
    total = multiplex(tones, shifts, T)
    h = bandpass_response(OPTICAL, shifts[keep], 50e9, kind, 4)
    out = apply_optical_filter(total, h)
    assert out == pytest.approx(tones[keep] * np.exp(-2j * np.pi * shifts[keep] * T), abs=1e-9)



@pytest.mark.skipif(not gpu_available(), reason="sem GPU CUDA ou sem CuPy")
@pytest.mark.parametrize("kind, order", [("rectangular", 1), ("supergaussian", 1),
                                         ("supergaussian", 4)])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("seed", [0, 1])
def test_optical_filter_on_the_gpu_matches_the_cpu(kind, order, n_pol, seed):
    rng = np.random.default_rng(seed)
    field = rng.standard_normal((n_pol, N)) + 1j * rng.standard_normal((n_pol, N))
    h = bandpass_response(OPTICAL, 50e9, 100e9, kind, order)
    got = apply_optical_filter(field, h, "gpu")
    assert isinstance(got, np.ndarray)
    assert got == pytest.approx(apply_optical_filter(field, h), abs=1e-13 * float(np.max(np.abs(field))))
