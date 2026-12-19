import numpy as np
import pytest
from simcopy.core.signal import TimeGrid


@pytest.mark.parametrize("sampling_rate, dt", [
  (10e9, 1e-10),
  (20e9, 5e-11),
  (1e12, 1e-12),
])
def test_dt(sampling_rate, dt):
    abs_error, rel_error = 0, 1e-12
    g = TimeGrid(sampling_rate, 100)
    assert g.dt == pytest.approx(dt, abs=abs_error, rel=rel_error)

@pytest.mark.parametrize("n_samples, sampling_rate, exp_duration", [
  (100, 1e9, 1e-7),
  (200, 2e9, 1e-7),
  (1000, 1e12, 1e-9),
])
def test_duration(n_samples, sampling_rate, exp_duration):
    abs_error, rel_error = 0, 1e-12
    g = TimeGrid(sampling_rate, n_samples)
    assert g.duration == pytest.approx(exp_duration, abs=abs_error, rel=rel_error)

@pytest.mark.parametrize("n_samples, sampling_rate, t0, first, last", [
  (100, 1e9, 0.0, 0.0, 99e-9),
  (200, 2e9, 0.0, 0.0, 99.5e-9),
  (1000, 1e12, 0.0, 0.0, 999e-12),
  (100, 1e9, 1e-6, 1e-6, 1.099e-6),
])
def test_time(n_samples, sampling_rate, t0, first, last):
    abs_error, rel_error = 0, 1e-12
    g = TimeGrid(sampling_rate, n_samples, t0)
    assert len(g.time) == n_samples
    assert g.time[0] == pytest.approx(first, abs=abs_error, rel=rel_error)
    assert g.time[-1] == pytest.approx(last, abs=abs_error, rel=rel_error)

@pytest.mark.parametrize("n_samples, sampling_rate, df, f_min, f_max", [
  (100, 1e9, 1e7, -5e8, 4.9e8),
  (200, 2e9, 1e7, -1e9, 9.9e8),
  (1000, 1e12, 1e9, -5e11, 4.99e11),
  (5, 10e9, 2e9, -4e9, 4e9),
])
def test_freq_limits(n_samples, sampling_rate, df, f_min, f_max):
    abs_error, rel_error = 0, 1e-12
    g = TimeGrid(sampling_rate, n_samples)
    assert len(g.freq) == n_samples
    assert [g.freq[0], g.freq[1], g.freq.min(), g.freq.max()] == pytest.approx(
        [0, df, f_min, f_max], abs=abs_error, rel=rel_error)

@pytest.mark.parametrize("n_samples, sampling_rate, exp_freq, exp_omega, exp_optical_frequency", [
  (4, 4.0,
   [0, 1, -2, -1],
   [0, 2 * np.pi, -4 * np.pi, -2 * np.pi],
   [0, -1, 2, 1]),
  (5, 5.0,
   [0, 1, 2, -2, -1],
   [0, 2 * np.pi, 4 * np.pi, -4 * np.pi, -2 * np.pi],
   [0, -1, -2, 2, 1]),
  (8, 16e9,
   [0, 2e9, 4e9, 6e9, -8e9, -6e9, -4e9, -2e9],
   [0, 4e9 * np.pi, 8e9 * np.pi, 12e9 * np.pi, -16e9 * np.pi, -12e9 * np.pi, -8e9 * np.pi, -4e9 * np.pi],
   [0, -2e9, -4e9, -6e9, 8e9, 6e9, 4e9, 2e9]),
])
def test_freq_omega_optical_arrays(n_samples, sampling_rate, exp_freq, exp_omega, exp_optical_frequency):
    abs_error, rel_error = 0, 1e-12
    g = TimeGrid(sampling_rate, n_samples)
    assert g.freq == pytest.approx(exp_freq, abs=abs_error, rel=rel_error)
    assert g.omega == pytest.approx(exp_omega, abs=abs_error, rel=rel_error)
    assert g.optical_frequency == pytest.approx(exp_optical_frequency, abs=abs_error, rel=rel_error)

@pytest.mark.parametrize("sampling_rate, exp", [
  (-1e9, "sampling_rate deve ser positiva"),
  (0, "sampling_rate deve ser positiva"),
])
def test_invalid_sampling_rate(sampling_rate, exp):
    with pytest.raises(ValueError, match=exp):
        TimeGrid(sampling_rate, 100)

@pytest.mark.parametrize("n_samples, exp", [
  (-100, "n_samples deve ser positivo"),
  (0, "n_samples deve ser positivo"),
])
def test_invalid_n_samples(n_samples, exp):
    with pytest.raises(ValueError, match=exp):
        TimeGrid(1e9, n_samples)
