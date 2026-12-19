import dataclasses
from pathlib import Path
import numpy as np
import pytest
from simcopy.config.channel import QAM16
from simcopy.config.io import load
from simcopy.config.link import FiberConfig, LinkConfig, SpanConfig
from simcopy.core.device import gpu_available
from simcopy.core.units import dbm_to_w, w_to_dbm
from simcopy.kernels.common.filters import lowpass_response
from simcopy.kernels.measurement.coherent import ber_square_qam
from simcopy.pipelines.runner import run, with_value

EXAMPLES = Path(__file__).resolve().parents[4] / "examples"
QUIET = (("simulation.shot_noise", False), ("simulation.thermal_noise", False))


def scenario(name, n_symbols, *changes):
    system, simulation = load(EXAMPLES / name)
    rate = min(c.symbol_rate for c in system.channels)
    system, simulation = with_value(system, simulation, "simulation.simulation_window",
                                    n_symbols / rate)
    for path, value in changes:
        system, simulation = with_value(system, simulation, path, value)
    return system, simulation


@pytest.mark.parametrize("length", [10e3, 20e3, 40e3])
@pytest.mark.parametrize("attenuation", [0.2e-3, 0.35e-3])
@pytest.mark.parametrize("precision, tolerance_db", [("double", 1e-9), ("single", 1e-4)])
def test_received_power_is_launch_minus_fiber_loss(length, attenuation, precision,
                                                    tolerance_db):
    system, simulation = scenario("imdd_ook_mzm.yaml", 1024,
                                  ("link.spans[0].fiber.length", length),
                                  ("link.spans[0].fiber.attenuation", attenuation),
                                  ("simulation.precision", precision))
    r = run(system, simulation)
    launched = w_to_dbm(r.output("ch0.tx.modulator").power)
    assert w_to_dbm(r.received_power(0)) == pytest.approx(launched - attenuation * length,
                                                          abs=tolerance_db)


@pytest.mark.parametrize("name, lasers", [
    ("imdd_ook_mzm.yaml", ["channels[0].tx.frontend.laser.linewidth"]),
    ("imdd_pam4_mzm.yaml", ["channels[0].tx.frontend.laser.linewidth"]),
    ("coerente_qpsk.yaml", ["channels[0].tx.laser.linewidth", "channels[0].rx.lo.linewidth"]),
    ("coerente_bpsk.yaml", ["channels[0].tx.laser.linewidth", "channels[0].rx.lo.linewidth"]),
])
@pytest.mark.parametrize("n_symbols", [1024, 4096])
def test_noiseless_system_has_no_errors(name, lasers, n_symbols):
    system, simulation = scenario(name, n_symbols, *QUIET, *((p, 0.0) for p in lasers))
    m = run(system, simulation).metrics[0]
    assert m.errors == 0
    assert m.n_bits > 0


@pytest.mark.parametrize("density", [1e-9, 2e-9, 4e-9])
@pytest.mark.parametrize("length", [10e3, 20e3])
@pytest.mark.parametrize("precision", ["double", "single"])
def test_thermal_limited_q_matches_agrawal(density, length, precision):
    system, simulation = scenario(
        "imdd_ook_mzm.yaml", 4096, ("simulation.shot_noise", False),
        ("simulation.precision", precision),
        ("channels[0].rx.photodiode.thermal_noise_density", density),
        ("channels[0].tx.frontend.laser.linewidth", 0.0),
        ("channels[0].tx.driver.bandwidth_factor", 4.0),
        ("link.spans[0].fiber.length", length), ("link.spans[0].fiber.dispersion", 0.0))
    r = run(system, simulation)
    pd, fiber = system.channels[0].rx.photodiode, system.link.spans[0].fiber
    grid = r.context.grid
    h = lowpass_response(grid.freq, pd.bandwidth_factor * system.channels[0].symbol_rate,
                         pd.filter_type, pd.filter_order)
    sigma = density * np.sqrt(0.5 * grid.sampling_rate * np.mean(np.abs(h) ** 2))
    laser = system.channels[0].tx.frontend.laser.power
    one = pd.responsivity * laser * 10 ** (-fiber.attenuation * fiber.length / 10)
    assert r.metrics[0].q == pytest.approx(one / (2 * sigma), rel=0.05)


@pytest.mark.parametrize("modulation, powers_dbm", [
    (None, [-44.0, -42.0]),
    (QAM16, [-34.0, -32.0]),
])
@pytest.mark.parametrize("seed", [1, 2])
def test_counted_ber_matches_theory_with_white_noise(modulation, powers_dbm, seed):
    system, simulation = scenario("coerente_qpsk.yaml", 8192,
                                  ("channels[0].tx.laser.linewidth", 0.0),
                                  ("channels[0].rx.lo.linewidth", 0.0),
                                  ("simulation.root_seed", seed))
    if modulation is not None:
        system = dataclasses.replace(
            system, channels=(dataclasses.replace(system.channels[0], modulation=modulation),))
    name = system.channels[0].modulation.name
    for p in powers_dbm:
        s, _ = with_value(system, simulation, "channels[0].launch_power", dbm_to_w(p))
        m = run(s, simulation).metrics[0]
        expected = m.n_bits * ber_square_qam(10 ** (m.snr_db / 10), name)
        assert abs(m.errors - expected) < 4 * np.sqrt(expected) + 3


@pytest.mark.parametrize("length, dispersion", [(25e3, 16e-6), (50e3, 16e-6), (100e3, 4e-6)])
@pytest.mark.parametrize("precision", ["double", "single"])
@pytest.mark.parametrize("sps", [8, 16])
def test_chromatic_dispersion_is_compensated(length, dispersion, precision, sps):
    system, simulation = scenario("coerente_dp16qam.yaml", 4096,
                                  ("simulation.precision", precision))
    simulation = dataclasses.replace(simulation,
                                     sampling_rate=sps * system.channels[0].symbol_rate)
    b2b = run(system, simulation).metrics[0]
    fiber = FiberConfig(length=length, attenuation=0.0, dispersion=dispersion, n2=0.0)
    linked = dataclasses.replace(system, link=LinkConfig(spans=(SpanConfig(fiber),)))
    compensated = run(linked, simulation).metrics[0]
    assert compensated.snr_db == pytest.approx(b2b.snr_db, abs=0.3)
    raw, _ = with_value(linked, simulation, "channels[0].rx.dsp.cd_compensation", False)
    assert run(raw, simulation).metrics[0].snr_db < b2b.snr_db - 10


@pytest.mark.slow
@pytest.mark.parametrize("spacing", [20e9, 25e9])
@pytest.mark.parametrize("seed", [1, 2])
def test_inner_channels_are_worse_with_narrow_spacing(spacing, seed):
    system, simulation = scenario("imdd_wdm_4ch.yaml", 1024, ("channel_spacing", spacing),
                                  ("simulation.root_seed", seed))
    q = [run(system, simulation).metrics[i].q for i in range(4)]
    assert max(q[1], q[2]) < min(q[0], q[3])


@pytest.mark.parametrize("path", ["channels[0].rx.pbs.angle_deg", "channels[0].tx.pbc.angle_deg"])
@pytest.mark.parametrize("angle", [45.0, 30.0])
def test_dsp_undoes_a_rotated_polarization_splitter(path, angle):
    system, simulation = scenario("coerente_dp16qam.yaml", 4096)
    ideal = run(system, simulation).metrics[0]
    rotated, _ = with_value(system, simulation, path, angle)
    assert run(rotated, simulation).metrics[0].snr_db == pytest.approx(ideal.snr_db, abs=0.3)


@pytest.mark.parametrize("grid_sps", [9, 12, 15])
@pytest.mark.parametrize("seed", [0, 1])
def test_blind_receiver_works_with_a_fractional_adc_ratio(grid_sps, seed):
    system, simulation = scenario("coerente_dp16qam.yaml", 4096, ("simulation.root_seed", seed))
    c = system.channels[0]
    blind = dataclasses.replace(c.rx, dsp=dataclasses.replace(c.rx.dsp, mode="blind",
                                                              phase_window=81))
    system = dataclasses.replace(system, channels=(dataclasses.replace(c, rx=blind),))
    simulation = dataclasses.replace(simulation, force_power_of_two=False)
    reference = run(system, simulation).metrics[0]
    fractional = dataclasses.replace(simulation, sampling_rate=grid_sps * c.symbol_rate)
    assert run(system, fractional).metrics[0].snr_db == pytest.approx(reference.snr_db, abs=0.3)


def zr_snr(dbm, n_symbols, *changes):
    system, simulation = scenario("400zr_4ch_75ghz.yaml", n_symbols,
                                  ("link.booster.output_power", dbm_to_w(dbm)), *changes)
    return [m.snr_db for m in run(system, simulation).metrics.values()]


@pytest.mark.slow
@pytest.mark.parametrize("dbm", [0.0, 10.0])
def test_400zr_in_single_precision_matches_double(dbm):
    double = zr_snr(dbm, 4096)
    single = zr_snr(dbm, 4096, ("simulation.precision", "single"))
    assert single == pytest.approx(double, abs=0.05)


@pytest.mark.slow
@pytest.mark.parametrize("dbm", [0.0, 10.0])
def test_400zr_at_8_samples_per_symbol_matches_16(dbm):
    system, _ = load(EXAMPLES / "400zr_4ch_75ghz.yaml")
    rate = system.channels[0].symbol_rate
    sixteen = zr_snr(dbm, 8192)
    eight = zr_snr(dbm, 8192, ("simulation.sampling_rate", 8 * rate))
    assert eight == pytest.approx(sixteen, abs=0.25)


gpu = pytest.mark.skipif(not gpu_available(), reason="sem GPU CUDA ou sem CuPy")


@gpu
@pytest.mark.parametrize("precision, tolerance_db", [("double", 1e-6), ("single", 0.02)])
@pytest.mark.parametrize("length", [40e3, 80e3])
def test_coherent_link_on_the_gpu_matches_the_cpu(precision, tolerance_db, length):
    system, simulation = scenario("coerente_dp16qam.yaml", 4096,
                                  ("simulation.precision", precision))
    fiber = FiberConfig(length=length)
    linked = dataclasses.replace(system, link=LinkConfig(spans=(SpanConfig(fiber),)))
    cpu = run(linked, simulation).metrics[0].snr_db
    _, on_gpu = with_value(linked, simulation, "simulation.device", "gpu")
    assert run(linked, on_gpu).metrics[0].snr_db == pytest.approx(cpu, abs=tolerance_db)


@gpu
@pytest.mark.slow
@pytest.mark.parametrize("dbm", [0.0, 10.0])
def test_400zr_on_the_gpu_matches_the_cpu(dbm):
    cpu = zr_snr(dbm, 4096, ("simulation.precision", "single"))
    on_gpu = zr_snr(dbm, 4096, ("simulation.precision", "single"), ("simulation.device", "gpu"))
    assert on_gpu == pytest.approx(cpu, abs=0.05)
