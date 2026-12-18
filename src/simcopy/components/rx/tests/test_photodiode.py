import numpy as np
import pytest

from simcopy.components.rx.photodiode import Photodiode
from simcopy.config.components import PhotodiodeConfig
from simcopy.core.context import SimContext
from simcopy.core.grid import TimeGrid
from simcopy.core.signals import Domain, SignalError, SignalGeometry, Waveform
from simcopy.core.units import Q_ELECTRON
from simcopy.kernels.common.filters import lowpass_response, noise_bandwidth

RS = 10e9
FS = 160e9
N = 2 ** 14
QUIET = dict(shot_noise=False, thermal_noise_density=0.0)


def optical(power, n_pol=2, channel_id=0, domain=Domain.OPTICAL):
    s = np.zeros((n_pol, N), dtype=complex)
    s[0] = np.sqrt(power)
    g = SignalGeometry(n_symbols=N // 16, bits_per_symbol=1, samples_per_symbol=16, n_pol=1)
    return Waveform(samples=s, grid=TimeGrid(FS, N), domain=domain, geometry=g, channel_id=channel_id)


def context(seed=1):
    return SimContext(grid=TimeGrid(FS, N), root_seed=seed)


@pytest.mark.parametrize("power", [1e-5, 1e-3])
@pytest.mark.parametrize("responsivity", [0.8, 1.0])
@pytest.mark.parametrize("dark", [0.0, 10e-9])
def test_noiseless_current_is_responsivity_times_power(power, responsivity, dark):
    pd = Photodiode(PhotodiodeConfig(responsivity=responsivity, dark_current=dark, **QUIET), RS, id="rx.photodiode")
    y = pd(optical(power), context())
    assert y.samples[0].real == pytest.approx(np.full(N, responsivity * power + dark), rel=1e-9)
    assert np.all(y.samples.imag == 0.0)


@pytest.mark.parametrize("split", [0.0, 0.3, 0.5])
@pytest.mark.parametrize("power", [1e-4, 1e-3])
def test_both_polarizations_are_detected(split, power):
    x = optical(power)
    s = x.samples.copy()
    s[0] = np.sqrt((1 - split) * power)
    s[1] = np.sqrt(split * power)
    pd = Photodiode(PhotodiodeConfig(**QUIET), RS, id="rx.photodiode")
    y = pd(x.with_samples(s), context())
    assert y.samples[0].real == pytest.approx(np.full(N, power), rel=1e-9)


@pytest.mark.parametrize("density", [5e-12, 20e-12])
@pytest.mark.parametrize("bandwidth_factor", [0.75, 1.15])
def test_thermal_noise_variance_is_density_squared_times_noise_bandwidth(density, bandwidth_factor):
    cfg = PhotodiodeConfig(thermal_noise_density=density, shot_noise=False,
                           bandwidth_factor=bandwidth_factor)
    y = Photodiode(cfg, RS, id="rx.photodiode")(optical(1e-3), context()).samples[0].real
    grid = TimeGrid(FS, N)
    h = lowpass_response(grid.freq, bandwidth_factor * RS, cfg.filter_type, cfg.filter_order)
    assert np.var(y) == pytest.approx(density ** 2 * noise_bandwidth(h, grid.freq), rel=0.05)


@pytest.mark.parametrize("power", [1e-4, 1e-3])
@pytest.mark.parametrize("bandwidth_factor", [0.75, 1.15])
def test_shot_noise_variance_is_2qi_times_noise_bandwidth(power, bandwidth_factor):
    cfg = PhotodiodeConfig(thermal_noise_density=0.0, bandwidth_factor=bandwidth_factor)
    y = Photodiode(cfg, RS, id="rx.photodiode")(optical(power), context()).samples[0].real
    grid = TimeGrid(FS, N)
    h = lowpass_response(grid.freq, bandwidth_factor * RS, cfg.filter_type, cfg.filter_order)
    expected = 2 * Q_ELECTRON * power * noise_bandwidth(h, grid.freq)
    assert np.var(y) == pytest.approx(expected, rel=0.05)


@pytest.mark.parametrize("seed", [1, 2])
@pytest.mark.parametrize("block_id", ["ch0.rx.photodiode", "ch1.rx.photodiode"])
def test_noise_is_reproducible_per_seed_and_id(seed, block_id):
    pd = Photodiode(PhotodiodeConfig(), RS, id=block_id)
    a = pd(optical(1e-3), context(seed)).samples
    assert np.array_equal(a, pd(optical(1e-3), context(seed)).samples)
    other = Photodiode(PhotodiodeConfig(), RS, id=block_id + "x")(optical(1e-3), context(seed))
    assert not np.allclose(a, other.samples)


@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("channel_id", [None, 3])
def test_output_is_one_electrical_line(n_pol, channel_id):
    x = optical(1e-3, n_pol, channel_id)
    y = Photodiode(PhotodiodeConfig(), RS, id="rx.photodiode")(x, context())
    assert (y.domain, y.n_pol, y.channel_id, y.geometry, y.grid) == \
        (Domain.ELECTRICAL, 1, channel_id, x.geometry, x.grid)


@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("shot", [True, False])
def test_electrical_input_is_refused(n_pol, shot):
    pd = Photodiode(PhotodiodeConfig(shot_noise=shot), RS, id="rx.photodiode")
    with pytest.raises(SignalError, match="optical"):
        pd(optical(1e-3, n_pol, domain=Domain.ELECTRICAL), context())
