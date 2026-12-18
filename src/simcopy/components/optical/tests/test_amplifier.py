import numpy as np
import pytest

from simcopy.components.optical.amplifier import Amplifier
from simcopy.config.system import AmplifierConfig, ConfigError
from simcopy.core.context import SimContext
from simcopy.core.grid import TimeGrid
from simcopy.core.signals import Domain, SignalError, SignalGeometry, Waveform
from simcopy.core.units import db_to_lin
from simcopy.kernels.amplifier import ase_psd, nsp_from_noise_figure

FREQUENCY = 193.1e12
FS = 64e9
N = 2 ** 14


def waveform(power, n_pol=2, seed=0, domain=Domain.OPTICAL, n=N):
    rng = np.random.default_rng(seed)
    s = rng.standard_normal((n_pol, n)) + 1j * rng.standard_normal((n_pol, n))
    s *= np.sqrt(power / np.sum(np.mean(np.abs(s) ** 2, axis=1)))
    grid = TimeGrid(FS, n)
    geometry = SignalGeometry(n_symbols=n // 16, bits_per_symbol=1, samples_per_symbol=16,
                              n_pol=n_pol)
    return Waveform(samples=s, grid=grid, domain=domain, geometry=geometry)


def tones(powers, offsets, n=N):
    grid = TimeGrid(FS, n)
    s = sum(np.sqrt(p) * np.exp(-2j * np.pi * f * grid.time) for p, f in zip(powers, offsets))
    geometry = SignalGeometry(n_symbols=n // 16, bits_per_symbol=1, samples_per_symbol=16, n_pol=1)
    return Waveform(samples=np.atleast_2d(s), grid=grid, domain=Domain.OPTICAL, geometry=geometry)


def context(seed=1):
    return SimContext(grid=TimeGrid(FS, N), root_seed=seed)


@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("power", [1e-6, 1e-3, 1e-1])
def test_input_power(power, n_pol):
    amp = Amplifier(AmplifierConfig(output_power=1e-3), FREQUENCY)
    assert amp.input_power(waveform(power, n_pol)) == pytest.approx(power, abs=0, rel=1e-12)


@pytest.mark.parametrize("power", [1e-5, 1e-3])
@pytest.mark.parametrize("bin_spacing", [16, 160])
def test_input_power_counts_only_the_signal_band(power, bin_spacing):
    df = FS / N
    inside, outside = 40 * df, 40 * df + bin_spacing * df
    x = tones([power, 3 * power], [inside, outside])
    band = (inside - df / 2, inside + df / 2)
    amp = Amplifier(AmplifierConfig(output_power=1e-3), FREQUENCY, signal_band=band)
    assert amp.input_power(x) == pytest.approx(power, abs=0, rel=1e-9)


@pytest.mark.parametrize("power", [1e-5, 1e-3])
@pytest.mark.parametrize("sign", [1, -1])
def test_signal_band_uses_optical_frequency(power, sign):
    df = FS / N
    x = tones([power], [sign * 40 * df])
    band = (sign * 40 * df - df / 2, sign * 40 * df + df / 2)
    mirror = (-sign * 40 * df - df / 2, -sign * 40 * df + df / 2)
    amp = Amplifier(AmplifierConfig(output_power=1e-3), FREQUENCY, signal_band=band)
    amp_mirror = Amplifier(AmplifierConfig(output_power=1e-3), FREQUENCY, signal_band=mirror)
    assert amp.input_power(x) == pytest.approx(power, abs=0, rel=1e-9)
    assert amp_mirror.input_power(x) == pytest.approx(0.0, abs=1e-12 * power)


@pytest.mark.parametrize("gain_db", [0.0, 10.0, 20.0, 30.0])
@pytest.mark.parametrize("power", [1e-6, 1e-3, 1e-1])
def test_fixed_gain(power, gain_db):
    amp = Amplifier(AmplifierConfig(mode="fixed_gain", gain_db=gain_db), FREQUENCY)
    assert amp.gain(waveform(power)) == pytest.approx(db_to_lin(gain_db), abs=0, rel=1e-12)


@pytest.mark.parametrize("n_channels", [1, 2, 4])
@pytest.mark.parametrize("output_power", [1e-3, 1e-2])
@pytest.mark.parametrize("power", [1e-6, 1e-5, 1e-4])
def test_target_output_power(power, output_power, n_channels):
    amp = Amplifier(AmplifierConfig(output_power=output_power), FREQUENCY, n_channels=n_channels)
    expected = n_channels * output_power / power
    assert amp.gain(waveform(power)) == pytest.approx(expected, abs=0, rel=1e-12)


@pytest.mark.parametrize("n_channels", [1, 4])
@pytest.mark.parametrize("output_power", [1e-4, 1e-3])
def test_target_output_power_below_input_is_refused(output_power, n_channels):
    amp = Amplifier(AmplifierConfig(output_power=output_power), FREQUENCY, n_channels=n_channels)
    with pytest.raises(SignalError, match="ganho"):
        amp(waveform(10 * n_channels * output_power), context())


@pytest.mark.parametrize("gain_db", [10.0, 20.0, 30.0])
@pytest.mark.parametrize("ratio", [1e-3, 0.1, 1.0, 10.0])
def test_saturation_power(ratio, gain_db):
    saturation = 1e-2
    amp = Amplifier(AmplifierConfig(mode="fixed_gain", gain_db=gain_db,
                                    saturation_power=saturation), FREQUENCY)
    g0 = db_to_lin(gain_db)
    g = amp.gain(waveform(ratio * saturation))
    assert 1.0 < g < g0
    assert np.log(g) + (g - 1.0) * ratio == pytest.approx(np.log(g0), abs=1e-9)


@pytest.mark.parametrize("gain_db", [10.0, 20.0])
@pytest.mark.parametrize("ratios", [(1e-3, 1e-2), (1e-2, 1.0), (0.1, 10.0)])
def test_saturated_gain_falls_with_input_power(ratios, gain_db):
    amp = Amplifier(AmplifierConfig(mode="fixed_gain", gain_db=gain_db, saturation_power=1e-2),
                    FREQUENCY)
    low, high = (amp.gain(waveform(r * 1e-2)) for r in ratios)
    assert high < low


@pytest.mark.parametrize("gain_db", [10.0, 20.0, 30.0])
@pytest.mark.parametrize("power", [1e-9, 1e-8])
def test_small_signal_gain_is_unsaturated(power, gain_db):
    amp = Amplifier(AmplifierConfig(mode="fixed_gain", gain_db=gain_db, saturation_power=1.0),
                    FREQUENCY)
    assert amp.gain(waveform(power)) == pytest.approx(db_to_lin(gain_db), abs=0, rel=1e-5)


@pytest.mark.parametrize("config, match", [
    (AmplifierConfig(mode="fixed_gain"), "gain_db"),
    (AmplifierConfig(mode="target_output_power"), "output_power"),
    (AmplifierConfig(mode="fixed_gain", gain_db=10.0, saturation_power=0.0), "positiva"),
    (AmplifierConfig(mode="fixed_gain", gain_db=10.0, saturation_power=-1.0), "positiva"),
    (AmplifierConfig(output_power=1e-3, saturation_power=1e-2), "fixed_gain"),
])
@pytest.mark.parametrize("n_channels", [1, 3])
def test_inconsistent_configuration_is_refused(config, match, n_channels):
    with pytest.raises(ConfigError, match=match):
        Amplifier(config, FREQUENCY, n_channels=n_channels)


@pytest.mark.parametrize("gain_db", [10.0, 20.0])
@pytest.mark.parametrize("seed", [1, 2])
def test_single_polarization_field_comes_out_with_two(gain_db, seed):
    amp = Amplifier(AmplifierConfig(mode="fixed_gain", gain_db=gain_db), FREQUENCY)
    x = waveform(1e-3, n_pol=1)
    y = amp(x, context(seed))
    assert y.n_pol == 2
    assert np.mean(np.abs(y.samples[1]) ** 2) > 0.0


@pytest.mark.parametrize("noise_figure_db", [3.5, 5.0, 7.0])
@pytest.mark.parametrize("gain_db", [10.0, 20.0, 30.0])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_ase_power_per_polarization(gain_db, noise_figure_db, n_pol):
    amp = Amplifier(AmplifierConfig(mode="fixed_gain", gain_db=gain_db,
                                    noise_figure_db=noise_figure_db), FREQUENCY)
    x = waveform(1e-3, n_pol=n_pol)
    y = amp(x, context())
    g = db_to_lin(gain_db)
    signal = np.sqrt(g) * x.samples
    if n_pol == 1:
        signal = np.vstack([signal, np.zeros_like(signal)])
    noise = np.mean(np.abs(y.samples - signal) ** 2, axis=1)
    psd = ase_psd(nsp_from_noise_figure(db_to_lin(noise_figure_db), g), g, FREQUENCY)
    assert noise == pytest.approx(np.full(2, psd * FS), rel=5e-2)


@pytest.mark.parametrize("output_power", [1e-3, 1e-2])
@pytest.mark.parametrize("power", [1e-5, 1e-4])
def test_target_mode_ase_uses_the_imposed_gain(power, output_power):
    amp = Amplifier(AmplifierConfig(output_power=output_power, noise_figure_db=5.0), FREQUENCY)
    x = waveform(power)
    y = amp(x, context())
    g = output_power / power
    noise = np.mean(np.abs(y.samples - np.sqrt(g) * x.samples) ** 2)
    psd = ase_psd(nsp_from_noise_figure(db_to_lin(5.0), g), g, FREQUENCY)
    assert noise == pytest.approx(psd * FS, rel=5e-2)


@pytest.mark.parametrize("power", [1e-5, 1e-3])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_unit_gain_adds_no_noise(power, n_pol):
    amp = Amplifier(AmplifierConfig(mode="fixed_gain", gain_db=0.0), FREQUENCY)
    x = waveform(power, n_pol=n_pol)
    y = amp(x, context())
    assert y.samples[:n_pol] == pytest.approx(x.samples, abs=0, rel=1e-12)


@pytest.mark.parametrize("seed", [1, 2, 3])
@pytest.mark.parametrize("gain_db", [10.0, 20.0])
def test_noise_is_reproducible_per_seed_and_id(seed, gain_db):
    config = AmplifierConfig(mode="fixed_gain", gain_db=gain_db)
    x = waveform(1e-3)
    a = Amplifier(config, FREQUENCY, id="span0.amplifier")
    b = Amplifier(config, FREQUENCY, id="span1.amplifier")
    first = a(x, context(seed)).samples
    assert a(x, context(seed)).samples == pytest.approx(first, abs=0, rel=1e-15)
    assert not np.allclose(b(x, context(seed)).samples, first)
    assert not np.allclose(a(x, context(seed + 10)).samples, first)


@pytest.mark.parametrize("gain_db", [10.0, 20.0])
@pytest.mark.parametrize("channel_id", [None, 0, 2])
def test_output_keeps_grid_geometry_and_channel(gain_db, channel_id):
    amp = Amplifier(AmplifierConfig(mode="fixed_gain", gain_db=gain_db), FREQUENCY)
    x = waveform(1e-3)
    x = Waveform(samples=x.samples, grid=x.grid, domain=x.domain, geometry=x.geometry,
                 f0=5e9, channel_id=channel_id)
    y = amp(x, context())
    assert (y.grid, y.geometry, y.f0, y.channel_id, y.domain) == \
        (x.grid, x.geometry, x.f0, x.channel_id, Domain.OPTICAL)


@pytest.mark.parametrize("mode, kwargs", [("fixed_gain", {"gain_db": 10.0}),
                                          ("target_output_power", {"output_power": 1e-3})])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_electrical_input_is_refused(mode, kwargs, n_pol):
    amp = Amplifier(AmplifierConfig(mode=mode, **kwargs), FREQUENCY)
    with pytest.raises(SignalError, match="optical"):
        amp(waveform(1e-6, n_pol=n_pol, domain=Domain.ELECTRICAL), context())


@pytest.mark.parametrize("gain_db", [-3.0, -10.0])
def test_fixed_gain_below_one_is_refused_with_signal_error(gain_db):
    amp = Amplifier(AmplifierConfig(mode="fixed_gain", gain_db=gain_db), FREQUENCY)
    with pytest.raises(SignalError):
        amp(waveform(1e-3), context())


@pytest.mark.parametrize("outside", [1e-3, 1e-2])
@pytest.mark.parametrize("gain_db", [10.0, 20.0])
def test_saturation_ignores_power_outside_the_channels(outside, gain_db):
    cfg = AmplifierConfig(mode="fixed_gain", gain_db=gain_db, saturation_power=1e-2)
    amp = Amplifier(cfg, FREQUENCY, signal_band=(-5e9, 5e9))
    inside_only = tones([1e-3], [0.0])
    with_outside = tones([1e-3, outside], [0.0, 20e9])
    assert amp.gain(with_outside) == pytest.approx(amp.gain(inside_only), abs=0, rel=1e-9)


@pytest.mark.parametrize("gain_db", [10.0, 20.0])
@pytest.mark.parametrize("power", [1e-3, 5e-3])
def test_saturation_without_band_uses_total_power(gain_db, power):
    cfg = AmplifierConfig(mode="fixed_gain", gain_db=gain_db, saturation_power=1e-2)
    banded = Amplifier(cfg, FREQUENCY, signal_band=(-5e9, 5e9))
    whole = Amplifier(cfg, FREQUENCY)
    assert whole.gain(tones([power], [0.0])) == \
        pytest.approx(banded.gain(tones([power], [0.0])), abs=0, rel=1e-9)
