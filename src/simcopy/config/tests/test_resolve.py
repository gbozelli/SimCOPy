from pathlib import Path
from types import SimpleNamespace
import pytest
from simcopy.config.io import load
from simcopy.config.resolve import resolve, resolve_fiber, resolve_rate_equation_laser, edge_guard_symbols
from simcopy.config.channel import CoherentChannel, Pol
from simcopy.config.components import RateEquationLaserConfig
from simcopy.config.link import LinkConfig, SpanConfig, FiberConfig
from simcopy.config.system import SystemConfig
from simcopy.config.simulation import SimulationConfig
from simcopy.core.units import C_LIGHT, beta2_from_dispersion, beta3_from_dispersion, gamma_from_n2

EXAMPLES = Path(__file__).parents[4] / "examples"


def _sys(*symbol_rates, center_frequency=193.7e12, length=80e3):
    chans = tuple(CoherentChannel(index=i, symbol_rate=r, seed=i, pol=Pol.SP)
                  for i, r in enumerate(symbol_rates))
    return SystemConfig(channels=chans, link=LinkConfig(spans=(SpanConfig(FiberConfig(length)),)),
                        center_frequency=center_frequency)

def _laser(**kw):
    base = dict(cavity_length=300e-6, cavity_width=3e-6, cavity_height=0.2e-6, group_index=3.4,
                mirror_loss=2410.0, internal_loss=1510.0, differential_gain=4e-20,
                transparency_density=1.25e24, confinement=1.0, carrier_lifetime=2.1e-9,
                spontaneous_emission_factor=1.5, gain_compression=1.8e-23,
                linewidth_enhancement=3.0)
    return RateEquationLaserConfig(**(base | kw))

@pytest.mark.parametrize("symbol_rate, sps, n_symbols, power_of_two, sampling_rate, n_samples", [
    (59.84e9, 16, 1024, True, 957.44e9, 16384),
    (59.84e9, 16, 1000, True, 957.44e9, 16384),
    (59.84e9, 16, 1000, False, 957.44e9, 16000),
    (32e9, 8, 2**18, True, 256e9, 2**21),
    (10e9, 16, 1000, False, 160e9, 16000),
])
def test_grid_from_symbols(symbol_rate, sps, n_symbols, power_of_two, sampling_rate, n_samples):
    sim = SimulationConfig.from_symbols(symbol_rate, sps, n_symbols, force_power_of_two=power_of_two)
    r = resolve(_sys(symbol_rate), sim)
    assert r.grid.sampling_rate == pytest.approx(sampling_rate, abs=0, rel=1e-12)
    assert r.grid.n_samples == r.n_samples == n_samples
    assert r.window == pytest.approx(n_samples / sampling_rate, abs=0, rel=1e-12)

@pytest.mark.parametrize("symbol_rates, sps, n_symbols, exp_sps, exp_n_symbols", [
    ((59.84e9,), 16, 1024, (16,), (1024,)),
    ((32e9, 16e9), 16, 1024, (16, 32), (1024, 512)),
    ((32e9, 32e9, 32e9), 8, 1000, (8, 8, 8), (1024, 1024, 1024)),
    ((40e9, 10e9), 4, 512, (4, 16), (512, 128)),
])
def test_samples_per_symbol_and_symbols_per_channel(symbol_rates, sps, n_symbols, exp_sps,
                                                    exp_n_symbols):
    r = resolve(_sys(*symbol_rates), SimulationConfig.from_symbols(symbol_rates[0], sps, n_symbols))
    assert tuple(c.samples_per_symbol for c in r.channels) == exp_sps
    assert tuple(c.n_symbols for c in r.channels) == exp_n_symbols
    assert all(c.geometry.n_symbols == c.n_symbols for c in r.channels)

@pytest.mark.parametrize("f_THz", [191.0, 193.7, 196.0])
def test_fiber_uses_wavelength_from_frequency(f_THz):
    r = resolve(_sys(59.84e9, center_frequency=f_THz * 1e12),
                SimulationConfig.from_symbols(59.84e9, 16, 1024))
    lam = C_LIGHT / (f_THz * 1e12)
    assert r.fibers[0].beta2 == pytest.approx(beta2_from_dispersion(16e-6, lam), abs=0, rel=1e-12)
    assert r.fibers[0].gamma == pytest.approx(gamma_from_n2(2.6e-20, 80e-12, lam), abs=0, rel=1e-12)

@pytest.mark.parametrize("dispersion, center_frequency", [
    (16e-6, 193.7e12),
    (17e-6, 193.4e12),
    (-2e-6, 196.0e12),
])
def test_beta2_sign_opposite_to_dispersion(dispersion, center_frequency):
    f = resolve_fiber(FiberConfig(80e3, dispersion=dispersion), center_frequency)
    assert f.beta2 * dispersion < 0

@pytest.mark.parametrize("dispersion, slope, center_frequency", [
    (16e-6, None, 193.7e12),
    (16e-6, 0.08e3, 193.7e12),
    (17e-6, 0.0, 193.4e12),
    (4e-6, 0.05e3, 196.0e12),
])
def test_beta3_only_with_dispersion_slope(dispersion, slope, center_frequency):
    f = resolve_fiber(FiberConfig(80e3, dispersion=dispersion, dispersion_slope=slope),
                      center_frequency)
    lam = C_LIGHT / center_frequency
    exp = 0.0 if slope is None else beta3_from_dispersion(dispersion, slope, lam)
    assert f.beta3 == pytest.approx(exp, abs=0, rel=1e-12)

@pytest.mark.parametrize("beta2s, lengths, sampling_rate, symbol_rate, guard", [
    ((), (), 160e9, 10e9, 11),
    ((), (), 957.44e9, 59.84e9, 61),
    ((-2e-26,), (80e3,), 1e12, 10e9, 62),
    ((-2e-26,), (20e3,), 160e9, 10e9, 14),
    ((-2.17e-26,), (120e3,), 957.44e9, 59.84e9, 530),
    ((-2e-26, -2e-26), (40e3, 40e3), 1e12, 10e9, 62),
    ((-2e-26, 2e-26), (40e3, 40e3), 1e12, 10e9, 62),
])
def test_edge_guard_symbols(beta2s, lengths, sampling_rate, symbol_rate, guard):
    fibers = [SimpleNamespace(beta2=b) for b in beta2s]
    assert edge_guard_symbols(fibers, lengths, sampling_rate, symbol_rate) == guard

@pytest.mark.parametrize("group_index, mirror_loss, internal_loss, photon_lifetime, efficiency", [
    (3.4, 2410.0, 1510.0, 2.89316e-12, 0.614796),
    (3.4, 4820.0, 1510.0, 1.79166e-12, 0.761453),
    (3.6, 2410.0, 3000.0, 2.21965e-12, 0.445471),
])
def test_rate_equation_laser_derived(group_index, mirror_loss, internal_loss, photon_lifetime,
                                     efficiency):
    r = resolve_rate_equation_laser(_laser(group_index=group_index, mirror_loss=mirror_loss,
                                           internal_loss=internal_loss), 193.4e12)
    assert r.photon_lifetime == pytest.approx(photon_lifetime, abs=0.000005e-12)
    assert r.differential_efficiency == pytest.approx(efficiency, abs=5e-7)
    assert r.group_velocity == pytest.approx(C_LIGHT / group_index, abs=0, rel=1e-12)

@pytest.mark.parametrize("file, sampling_rate, n_samples, sps, n_symbols", [
    ("400zr_4ch_75ghz.yaml", 957.44e9, 2**22, (16, 16, 16, 16), (2**18,) * 4),
    ("coerente_bpsk.yaml", 160e9, 2**19, (16,), (2**15,)),
    ("coerente_dp16qam.yaml", 957.44e9, 2**18, (16,), (2**14,)),
    ("coerente_dp64qam.yaml", 512e9, 2**18, (16,), (2**14,)),
    ("imdd_ook_dml.yaml", 160e9, 2**15, (16,), (2**11,)),
    ("imdd_pam4_mzm.yaml", 160e9, 2**16, (16,), (2**12,)),
    ("imdd_wdm_4ch.yaml", 320e9, 2**16, (32, 32, 32, 32), (2**11,) * 4),
])
def test_examples_resolve(file, sampling_rate, n_samples, sps, n_symbols):
    s, sim = load(EXAMPLES / file)
    r = resolve(s, sim)
    assert sim.sampling_rate == pytest.approx(sampling_rate, abs=0, rel=1e-12)
    assert r.n_samples == n_samples
    assert tuple(c.samples_per_symbol for c in r.channels) == sps
    assert tuple(c.n_symbols for c in r.channels) == n_symbols

@pytest.mark.parametrize("span, gamma_per_w_km", [
    (0, 1.3),
])
def test_400zr_gamma_matches_vpi(span, gamma_per_w_km):
    s, sim = load(EXAMPLES / "400zr_4ch_75ghz.yaml")
    assert resolve(s, sim).fibers[span].gamma * 1e3 == pytest.approx(gamma_per_w_km, rel=0.02)
