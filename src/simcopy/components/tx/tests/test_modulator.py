import numpy as np
import pytest

from simcopy.components.tx.modulator import ExternalModulator, arm_amplitudes
from simcopy.config.components import CWLaserConfig, MZMConfig
from simcopy.core.context import SimContext
from simcopy.core.grid import TimeGrid
from simcopy.core.signals import Domain, SignalError, SignalGeometry, Waveform

FREQUENCY = 193.7e12
FS = 80e9


def electrical(values, channel_id=0, domain=Domain.ELECTRICAL):
    values = np.atleast_1d(np.asarray(values, dtype=float))
    g = SignalGeometry(n_symbols=values.size // 8, bits_per_symbol=1, samples_per_symbol=8, n_pol=1)
    return Waveform(samples=values.astype(complex)[None, :], grid=TimeGrid(FS, values.size),
                    domain=domain, geometry=g, channel_id=channel_id)


def context(n):
    return SimContext(grid=TimeGrid(FS, n), root_seed=1)


@pytest.mark.parametrize("loss_db", [0.0, 3.0, 6.0])
@pytest.mark.parametrize("extinction_db", [10.0, 20.0, 30.0, np.inf])
def test_arm_amplitudes_give_the_loss_and_the_extinction(loss_db, extinction_db):
    a1, a2 = arm_amplitudes(loss_db, extinction_db)
    assert a1 + a2 == pytest.approx(10 ** (-loss_db / 20), abs=0, rel=1e-12)
    assert (a1 - a2) / (a1 + a2) == pytest.approx(10 ** (-extinction_db / 20), abs=1e-15)


@pytest.mark.parametrize("power", [1e-3, 1e-2])
@pytest.mark.parametrize("loss_db", [0.0, 6.0])
@pytest.mark.parametrize("extinction_db", [15.0, 30.0])
def test_levels_one_and_zero_reach_full_and_minimum_transmission(power, loss_db, extinction_db):
    mzm = MZMConfig(vpi=5.0, vbias=2.5, insertion_loss_db=loss_db, extinction_ratio_db=extinction_db)
    mod = ExternalModulator(CWLaserConfig(power=power, linewidth=0.0), mzm, FREQUENCY, drive_amplitude=0.25)
    a1, a2 = arm_amplitudes(loss_db, extinction_db)
    on = mod(electrical(np.ones(64)), context(64)).samples[0]
    off = mod(electrical(np.zeros(64)), context(64)).samples[0]
    assert np.abs(on) ** 2 == pytest.approx(np.full(64, power * (a1 + a2) ** 2), rel=1e-9)
    assert np.abs(off) ** 2 == pytest.approx(np.full(64, power * (a1 - a2) ** 2), rel=1e-6)


@pytest.mark.parametrize("level", [0.1, 0.5, 0.9])
@pytest.mark.parametrize("vpi", [3.0, 5.0])
def test_transmission_is_the_push_pull_cosine(level, vpi):
    mzm = MZMConfig(vpi=vpi, vbias=vpi / 2, insertion_loss_db=0.0, extinction_ratio_db=np.inf)
    mod = ExternalModulator(CWLaserConfig(power=1e-3, linewidth=0.0), mzm, FREQUENCY, drive_amplitude=0.25)
    y = mod(electrical(np.full(64, level)), context(64)).samples[0]
    v = 0.25 * vpi * (2 * level - 1)
    expected = np.cos(np.pi * (2 * v - vpi / 2) / (2 * vpi)) ** 2 * 1e-3
    assert np.abs(y) ** 2 == pytest.approx(np.full(64, expected), rel=1e-9)


@pytest.mark.parametrize("bandwidth", [5e9, 20e9])
@pytest.mark.parametrize("order", [2, 3])
def test_s21_smooths_the_field(bandwidth, order):
    x = np.repeat(np.random.default_rng(0).integers(0, 2, 64), 8).astype(float)
    ideal = MZMConfig(insertion_loss_db=0.0, extinction_ratio_db=np.inf)
    slow = MZMConfig(insertion_loss_db=0.0, extinction_ratio_db=np.inf, s21_bandwidth=bandwidth,
                     s21_order=order)
    laser = CWLaserConfig(linewidth=0.0)
    a = np.abs(ExternalModulator(laser, ideal, FREQUENCY, drive_amplitude=0.25)(electrical(x), context(x.size)).samples[0])
    b = np.abs(ExternalModulator(laser, slow, FREQUENCY, drive_amplitude=0.25)(electrical(x), context(x.size)).samples[0])
    assert np.max(np.abs(np.diff(b))) < np.max(np.abs(np.diff(a)))


@pytest.mark.parametrize("channel_offset", [0.0, -75e9, 75e9])
@pytest.mark.parametrize("channel_id", [0, 2])
def test_output_is_optical_in_x_at_the_channel(channel_offset, channel_id):
    mod = ExternalModulator(CWLaserConfig(), MZMConfig(), FREQUENCY, channel_offset=channel_offset, drive_amplitude=0.25)
    y = mod(electrical(np.full(64, 0.5), channel_id), context(64))
    assert (y.domain, y.n_pol, y.reference_offset, y.channel_id) == \
        (Domain.OPTICAL, 2, channel_offset, channel_id)
    assert np.all(y.samples[1] == 0.0)


@pytest.mark.parametrize("n", [64, 128])
@pytest.mark.parametrize("drive", [0.25, 0.5])
def test_optical_input_is_refused(n, drive):
    mod = ExternalModulator(CWLaserConfig(), MZMConfig(), FREQUENCY, drive_amplitude=drive)
    with pytest.raises(SignalError, match="electrical"):
        mod(electrical(np.zeros(n), domain=Domain.OPTICAL), context(n))
