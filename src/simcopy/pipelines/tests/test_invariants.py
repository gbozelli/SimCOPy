import dataclasses
from pathlib import Path
import pytest
from simcopy.config.io import load
from simcopy.pipelines.runner import run, sweep, with_value

EXAMPLES = Path(__file__).resolve().parents[4] / "examples"


def scenario(name, n_symbols, *changes):
    system, simulation = load(EXAMPLES / name)
    rate = min(c.symbol_rate for c in system.channels)
    system, simulation = with_value(system, simulation, "simulation.simulation_window",
                                    n_symbols / rate)
    for path, value in changes:
        system, simulation = with_value(system, simulation, path, value)
    return system, simulation


def plain(metrics):
    return {ch: dataclasses.asdict(m) for ch, m in metrics.items()}


@pytest.mark.xfail(strict=True,
                   reason="a frequência do canal vem da posição na lista, não do índice")
@pytest.mark.parametrize("order", [(3, 2, 1, 0), (1, 0, 3, 2), (2, 3, 0, 1)])
def test_channel_order_does_not_change_metrics(order):
    system, simulation = scenario("imdd_wdm_4ch.yaml", 1024)
    shuffled = dataclasses.replace(system, channels=tuple(system.channels[i] for i in order))
    a, b = run(system, simulation).metrics, run(shuffled, simulation).metrics
    for ch in a:
        assert b[ch].q == pytest.approx(a[ch].q, rel=1e-6)


@pytest.mark.parametrize("n_symbols", [2048, 4096])
@pytest.mark.parametrize("density", [1e-9, 2e-9])
def test_doubling_sampling_rate_keeps_the_noise_limited_q(n_symbols, density):
    system, simulation = scenario("imdd_ook_mzm.yaml", n_symbols,
                                  ("channels[0].rx.photodiode.thermal_noise_density", density))
    a = run(system, simulation).metrics[0]
    _, doubled = with_value(system, simulation, "simulation.sampling_rate",
                            2 * simulation.sampling_rate)
    assert run(system, doubled).metrics[0].q == pytest.approx(a.q, rel=0.05)


@pytest.mark.parametrize("n_symbols", [4096, 8192])
@pytest.mark.parametrize("parameter", ["simulation.sampling_rate", "simulation.simulation_window"])
def test_doubling_the_grid_keeps_the_coherent_snr(n_symbols, parameter):
    system, simulation = scenario("coerente_qpsk.yaml", n_symbols)
    a = run(system, simulation).metrics[0]
    _, doubled = with_value(system, simulation, parameter,
                            2 * getattr(simulation, parameter.split(".")[1]))
    assert run(system, doubled).metrics[0].snr_db == pytest.approx(a.snr_db, abs=0.2)


@pytest.mark.parametrize("n_symbols", [2048, 4096])
@pytest.mark.parametrize("density", [1e-9, 2e-9])
def test_doubling_the_window_keeps_the_noise_limited_q(n_symbols, density):
    system, simulation = scenario("imdd_ook_mzm.yaml", n_symbols,
                                  ("channels[0].rx.photodiode.thermal_noise_density", density))
    a = run(system, simulation).metrics[0]
    _, doubled = with_value(system, simulation, "simulation.simulation_window",
                            2 * simulation.simulation_window)
    assert run(system, doubled).metrics[0].q == pytest.approx(a.q, rel=0.05)


@pytest.mark.parametrize("name, parameter, values", [
    ("imdd_ook_mzm.yaml", "link.spans[0].fiber.length", [10e3, 20e3, 30e3]),
    ("imdd_pam4_mzm.yaml", "link.spans[0].fiber.length", [5e3, 10e3]),
    ("coerente_qpsk.yaml", "channels[0].launch_power", [5e-8, 1e-7, 2e-7]),
])
def test_sweep_matches_separate_runs(name, parameter, values):
    system, simulation = scenario(name, 1024)
    s = sweep(system, simulation, parameter, values)
    for v, metrics in zip(values, s.metrics):
        alone = run(*with_value(system, simulation, parameter, v)).metrics
        assert plain(metrics) == plain(alone)
