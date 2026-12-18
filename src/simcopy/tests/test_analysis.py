import numpy as np
import pytest

from simcopy.analysis import chirp, electrical_spectrum, eye, optical_power, optical_spectrum
from simcopy.core.grid import TimeGrid
from simcopy.core.signals import Domain, SignalGeometry, Waveform

FS = 64e9
N = 4096


def waveform(rows, domain=Domain.OPTICAL):
    rows = np.atleast_2d(np.asarray(rows, dtype=complex))
    g = SignalGeometry(n_symbols=N // 16, bits_per_symbol=1, samples_per_symbol=16,
                       n_pol=rows.shape[0])
    return Waveform(samples=rows, grid=TimeGrid(FS, N), domain=domain, geometry=g)


def tone(power, shift):
    t = np.arange(N) / FS
    return np.sqrt(power) * np.exp(-2j * np.pi * shift * t)


@pytest.mark.parametrize("powers", [[1e-3], [1e-3, 2e-3], [5e-4, 0.0]])
@pytest.mark.parametrize("shift", [0.0, 2e9])
def test_optical_power_sums_the_polarizations(powers, shift):
    w = waveform([tone(p, shift) for p in powers])
    assert optical_power(w) == pytest.approx(np.full(N, sum(powers)), rel=1e-12)


@pytest.mark.parametrize("shift", [-3e9, 1e9, 4e9])
@pytest.mark.parametrize("weak", [0.0, 1e-4])
def test_chirp_of_a_shifted_carrier_is_the_shift(shift, weak):
    w = waveform([tone(1e-3, shift), tone(weak, -shift)])
    assert chirp(w) == pytest.approx(np.full(N, shift), rel=1e-6)


@pytest.mark.parametrize("floor", [0.02, 0.1])
@pytest.mark.parametrize("shift", [0.0, 1e9])
def test_chirp_is_nan_where_there_is_no_light(floor, shift):
    field = tone(1e-3, shift)
    field[: N // 4] *= 0.1 * np.sqrt(floor)
    dv = chirp(waveform(field), floor=floor)
    assert np.isnan(dv[: N // 4]).all()
    assert np.isfinite(dv[N // 4 + 1:]).all()


@pytest.mark.parametrize("shift", [-5e9, 2e9, 8e9])
@pytest.mark.parametrize("resolution", [None, 100e6])
def test_optical_spectrum_peaks_at_the_optical_shift(shift, resolution):
    f, s = optical_spectrum(waveform(tone(1e-3, shift)), resolution=resolution)
    assert np.all(np.diff(f) > 0)
    assert f[np.argmax(s)] == pytest.approx(shift, abs=FS / N)


@pytest.mark.parametrize("powers", [[1e-3], [1e-3, 3e-3]])
@pytest.mark.parametrize("shift", [0.0, 3e9])
def test_optical_spectrum_integrates_to_the_power(powers, shift):
    f, s = optical_spectrum(waveform([tone(p, shift) for p in powers]))
    assert np.sum(s) * (f[1] - f[0]) == pytest.approx(sum(powers), rel=1e-9)


@pytest.mark.parametrize("frequency", [1e9, 5e9])
@pytest.mark.parametrize("offset", [0.0, 2.0])
def test_electrical_spectrum_peaks_at_the_tone_and_ignores_the_mean(frequency, offset):
    t = np.arange(N) / FS
    x = offset + np.cos(2 * np.pi * frequency * t)
    f, s = electrical_spectrum(waveform(x, Domain.ELECTRICAL))
    assert f[0] == 0 and f[-1] == pytest.approx(FS / 2)
    assert f[np.argmax(s)] == pytest.approx(frequency, abs=FS / N)
    assert np.sum(s) * (f[1] - f[0]) == pytest.approx(0.5, rel=2e-2)


@pytest.mark.parametrize("sps", [4, 8])
@pytest.mark.parametrize("delay", [0, 3])
@pytest.mark.parametrize("span", [1, 2])
def test_eye_traces_are_centered_on_the_decision_instant(sps, delay, span):
    levels = np.random.default_rng(0).integers(0, 2, 64).astype(float)
    x = np.roll(np.repeat(levels, sps), delay + sps // 2)
    t, traces = eye(x, sps, delay + sps // 2, 4, 60, span=span)
    assert traces.shape == (56, span * sps)
    center = int(np.argmin(np.abs(t)))
    assert t[center] == 0
    assert traces[:, center] == pytest.approx(levels[4:60], abs=0)
