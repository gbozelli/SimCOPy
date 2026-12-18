import numpy as np
import pytest

from simcopy.components.tx.laser import CWLaser, DirectModulatedLaser, rate_equation_params
from simcopy.config.resolve import resolve_rate_equation_laser
from simcopy.config.components import CWLaserConfig, RateEquationLaserConfig
from simcopy.core.context import SimContext
from simcopy.core.grid import TimeGrid
from simcopy.core.signals import Domain, SignalError, SignalGeometry, Waveform
from simcopy.core.units import facet_power
from simcopy.kernels.tx.laser.rate_equations import steady_state

FREQUENCY = 193.7e12
FS = 160e9


def laser_config(**kw):
    base = dict(cavity_length=300e-6, cavity_width=3e-6, cavity_height=0.2e-6, group_index=3.4,
                mirror_loss=2410.0, internal_loss=1510.0, differential_gain=4e-20,
                transparency_density=1.25e24, confinement=1.0, carrier_lifetime=2.1e-9,
                spontaneous_emission_factor=1.5, gain_compression=1.8e-23,
                linewidth_enhancement=3.0)
    return RateEquationLaserConfig(**(base | kw))


def electrical(values, channel_id=0, n=None, domain=Domain.ELECTRICAL):
    values = np.asarray(values, dtype=float)
    n = values.size if n is None else n
    s = np.broadcast_to(values, (n,)).astype(complex)[None, :]
    g = SignalGeometry(n_symbols=n // 16, bits_per_symbol=1, samples_per_symbol=16, n_pol=1)
    return Waveform(samples=s, grid=TimeGrid(FS, n), domain=domain, geometry=g,
                    channel_id=channel_id)


def context(seed=1, n=1024):
    return SimContext(grid=TimeGrid(FS, n), root_seed=seed)


@pytest.mark.parametrize("power", [1e-4, 1e-3, 1e-2])
@pytest.mark.parametrize("linewidth", [0.0, 100e3, 10e6])
@pytest.mark.parametrize("channel_offset", [0.0, -75e9, 75e9])
def test_cw_laser_has_constant_power_in_x(power, linewidth, channel_offset):
    cfg = CWLaserConfig(power=power, linewidth=linewidth)
    y = CWLaser(cfg, FREQUENCY, channel_offset=channel_offset, rng_role="tx_laser_phase")(electrical(0.0, n=1024), context())
    assert np.abs(y.samples[0]) ** 2 == pytest.approx(np.full(1024, power), rel=1e-12)
    assert np.all(y.samples[1] == 0.0)
    assert (y.domain, y.reference_offset, y.channel_id) == (Domain.OPTICAL, channel_offset, 0)


@pytest.mark.parametrize("offset_bins", [-40, -3, 5, 40])
@pytest.mark.parametrize("power", [1e-3, 1e-2])
def test_cw_laser_offset_is_blue_for_positive_values(offset_bins, power):
    n = 1024
    offset = offset_bins * FS / n
    cfg = CWLaserConfig(power=power, linewidth=0.0)
    y = CWLaser(cfg, FREQUENCY, frequency_offset=offset, rng_role="tx_laser_phase")(electrical(0.0, n=n), context(n=n))
    spectrum = np.abs(np.fft.fft(y.samples[0])) ** 2
    peak = y.grid.optical_frequency[np.argmax(spectrum)]
    assert peak == pytest.approx(offset, abs=1e-6 * FS / n)


@pytest.mark.parametrize("linewidth", [1e6, 10e6])
@pytest.mark.parametrize("seed", [1, 2])
def test_cw_phase_noise_variance_follows_the_linewidth(linewidth, seed):
    n = 2 ** 16
    cfg = CWLaserConfig(power=1e-3, linewidth=linewidth)
    y = CWLaser(cfg, FREQUENCY, rng_role="tx_laser_phase")(electrical(0.0, n=n), context(seed, n))
    steps = np.angle(y.samples[0, 1:] * np.conj(y.samples[0, :-1]))
    assert np.var(steps) == pytest.approx(2 * np.pi * linewidth / FS, rel=0.05)


@pytest.mark.parametrize("channel_id", [0, 1, 5])
@pytest.mark.parametrize("seed", [1, 2])
def test_cw_noise_is_reproducible_per_channel_and_role(channel_id, seed):
    cfg = CWLaserConfig(linewidth=1e6)
    x = electrical(0.0, channel_id=channel_id, n=512)
    a = CWLaser(cfg, FREQUENCY, rng_role="tx_laser_phase")(x, context(seed, 512)).samples
    b = CWLaser(cfg, FREQUENCY, rng_role="tx_laser_phase")(x, context(seed, 512)).samples
    lo = CWLaser(cfg, FREQUENCY, rng_role="lo_laser_phase")(x, context(seed, 512)).samples
    other = CWLaser(cfg, FREQUENCY, rng_role="tx_laser_phase")(electrical(0.0, channel_id=channel_id + 1, n=512),
                                    context(seed, 512)).samples
    assert np.array_equal(a, b)
    assert not np.allclose(a, lo)
    assert not np.allclose(a, other)


@pytest.mark.parametrize("cls_kwargs", [{"rng_role": "tx_laser_phase"}, {"rng_role": "lo_laser_phase"}])
@pytest.mark.parametrize("n", [64, 512])
def test_cw_laser_needs_the_channel(cls_kwargs, n):
    with pytest.raises(SignalError, match="channel_id"):
        CWLaser(CWLaserConfig(), FREQUENCY, **cls_kwargs)(electrical(0.0, channel_id=None, n=n),
                                                          context(n=n))


@pytest.mark.parametrize("compression", [0.0, 1.8e-23])
@pytest.mark.parametrize("enhancement", [0.0, 3.0, 5.0])
def test_rate_equation_params_follow_config_and_resolve(compression, enhancement):
    cfg = laser_config(gain_compression=compression, linewidth_enhancement=enhancement)
    r = resolve_rate_equation_laser(cfg, FREQUENCY)
    p = rate_equation_params(cfg, r)
    assert (p.gain_coefficient, p.transparency_density, p.photon_lifetime, p.carrier_lifetime,
            p.volume, p.spontaneous_emission_rate, p.gain_compression, p.linewidth_enhancement) == \
        (r.gain_coefficient, cfg.transparency_density, r.photon_lifetime, cfg.carrier_lifetime,
         r.volume, r.spontaneous_emission_rate, compression, enhancement)


@pytest.mark.parametrize("bias", [1.5, 2.0, 3.0])
@pytest.mark.parametrize("modulation", [0.0, 0.5, 1.0])
@pytest.mark.parametrize("level", [0.0, 0.3, 1.0])
def test_dml_current_is_threshold_times_bias_plus_modulation(bias, modulation, level):
    cfg = laser_config()
    i_th = resolve_rate_equation_laser(cfg, FREQUENCY).threshold_current
    dml = DirectModulatedLaser(cfg, FREQUENCY, bias, modulation, noise=False)
    assert dml.current(electrical(level, n=64)) == \
        pytest.approx(np.full(64, i_th * (bias + modulation * level)), rel=1e-12)


@pytest.mark.parametrize("bias", [1.5, 2.5])
@pytest.mark.parametrize("channel_offset", [0.0, 75e9])
def test_dml_without_modulation_stays_at_the_bias_steady_state(bias, channel_offset):
    cfg = laser_config()
    r = resolve_rate_equation_laser(cfg, FREQUENCY)
    p = rate_equation_params(cfg, r)
    dml = DirectModulatedLaser(cfg, FREQUENCY, bias, 0.5, noise=False, max_step=1e-12,
                               channel_offset=channel_offset)
    y = dml(electrical(0.0, n=128), context(n=128))
    _, s_b = steady_state(r.threshold_current * bias, p)
    pe = facet_power(s_b, r.volume, r.group_velocity, cfg.mirror_loss, r.photon_energy)
    assert y.samples[0] == pytest.approx(np.full(128, np.sqrt(pe), dtype=complex), rel=1e-9)
    assert np.all(y.samples[1] == 0.0)
    assert (y.domain, y.reference_offset) == (Domain.OPTICAL, channel_offset)


@pytest.mark.parametrize("bias", [1.5, 2.5])
@pytest.mark.parametrize("modulation", [0.5, 1.0])
def test_dml_power_follows_the_drive(bias, modulation):
    cfg = laser_config()
    dml = DirectModulatedLaser(cfg, FREQUENCY, bias, modulation, noise=False, max_step=1e-12)
    x = np.repeat([0.0, 1.0, 0.0, 1.0], 256)
    p = np.abs(dml(electrical(x), context(n=x.size)).samples[0]) ** 2
    assert np.mean(p[200:256]) < np.mean(p[456:512])


@pytest.mark.parametrize("seed", [1, 2])
@pytest.mark.parametrize("bias", [1.5, 2.5])
def test_dml_noise_is_reproducible_and_needs_the_channel(seed, bias):
    dml = DirectModulatedLaser(laser_config(), FREQUENCY, bias, 0.5, max_step=1e-12, noise=True)
    a = dml(electrical(0.0, n=128), context(seed, 128)).samples
    b = dml(electrical(0.0, n=128), context(seed, 128)).samples
    assert np.array_equal(a, b)
    with pytest.raises(SignalError, match="channel_id"):
        dml(electrical(0.0, channel_id=None, n=128), context(seed, 128))


@pytest.mark.parametrize("noise", [True, False])
@pytest.mark.parametrize("bias", [1.5, 2.5])
def test_dml_refuses_optical_input(noise, bias):
    dml = DirectModulatedLaser(laser_config(), FREQUENCY, bias, 0.5, noise=noise)
    with pytest.raises(SignalError, match="electrical"):
        dml(electrical(0.0, n=64, domain=Domain.OPTICAL), context(n=64))
