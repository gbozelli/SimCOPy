import numpy as np
import pytest

from simcopy.components.optical.power import PowerControl
from simcopy.core.context import SimContext
from simcopy.core.grid import TimeGrid
from simcopy.core.signals import Domain, SignalError, SignalGeometry, Waveform

FS = 64e9
N = 1024


def waveform(power, n_pol=2, seed=0, domain=Domain.OPTICAL):
    rng = np.random.default_rng(seed)
    s = rng.standard_normal((n_pol, N)) + 1j * rng.standard_normal((n_pol, N))
    s *= np.sqrt(power / np.sum(np.mean(np.abs(s) ** 2, axis=1)))
    geometry = SignalGeometry(n_symbols=N // 16, bits_per_symbol=1, samples_per_symbol=16,
                              n_pol=n_pol)
    return Waveform(samples=s, grid=TimeGrid(FS, N), domain=domain, geometry=geometry)


def context():
    return SimContext(grid=TimeGrid(FS, N), root_seed=1)


@pytest.mark.parametrize("target", [1e-6, 1e-3, 0.1])
@pytest.mark.parametrize("power", [1e-5, 1e-3, 1.0])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_output_has_the_target_power(target, power, n_pol):
    y = PowerControl(target)(waveform(power, n_pol), context())
    assert y.power == pytest.approx(target, abs=0, rel=1e-12)


@pytest.mark.parametrize("target", [1e-6, 1e-3])
@pytest.mark.parametrize("seed", [0, 1, 2])
def test_waveform_shape_and_polarization_split_are_kept(target, seed):
    x = waveform(1e-3, seed=seed)
    y = PowerControl(target)(x, context())
    ratio = y.samples / x.samples
    assert ratio == pytest.approx(np.full_like(ratio, ratio[0, 0]), abs=0, rel=1e-12)
    assert ratio[0, 0].imag == 0.0


@pytest.mark.parametrize("target", [1e-6, 1e-3])
@pytest.mark.parametrize("power", [1e-5, 1e-3])
def test_output_keeps_grid_geometry_and_domain(target, power):
    x = waveform(power)
    y = PowerControl(target)(x, context())
    assert (y.grid, y.geometry, y.domain, y.reference_offset, y.channel_id) == \
        (x.grid, x.geometry, Domain.OPTICAL, x.reference_offset, x.channel_id)


@pytest.mark.parametrize("target", [1e-6, 1e-3])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_zero_input_is_refused(target, n_pol):
    x = waveform(1e-3, n_pol)
    with pytest.raises(SignalError, match="nula"):
        PowerControl(target)(x.with_samples(np.zeros_like(x.samples)), context())


@pytest.mark.parametrize("target", [1e-6, 1e-3])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_electrical_input_is_refused(target, n_pol):
    with pytest.raises(SignalError, match="optical"):
        PowerControl(target)(waveform(1e-3, n_pol, domain=Domain.ELECTRICAL), context())
