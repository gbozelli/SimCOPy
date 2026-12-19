import dataclasses
from pathlib import Path
import numpy as np
import pytest
from simcopy.config.io import load
from simcopy.pipelines.runner import run, sweep, with_value

EXAMPLES = Path(__file__).resolve().parents[4] / "examples"


def _small(name, n_symbols):
    system, simulation = load(EXAMPLES / name)
    rate = system.channels[0].symbol_rate
    return with_value(system, simulation, "simulation.simulation_window", n_symbols / rate)

def _plain(s):
    return [{ch: dataclasses.asdict(m) for ch, m in point.items()} for point in s.metrics]


@pytest.mark.parametrize("name, parameter, values", [
    ("imdd_ook_mzm.yaml", "link.spans[0].fiber.length", [10e3, 30e3, 50e3]),
    ("400zr_4ch_75ghz.yaml", "link.spans[0].fiber.length", [5e3, 10e3, 20e3]),
])
@pytest.mark.parametrize("processes", [2, None])
def test_parallel_sweep_matches_sequential(name, parameter, values, processes):
    system, simulation = _small(name, 1024)
    sequential = sweep(system, simulation, parameter, values)
    parallel = sweep(system, simulation, parameter, values, processes=processes)
    assert _plain(parallel) == _plain(sequential)
    assert parallel.received_power == sequential.received_power


@pytest.mark.parametrize("keep_results", [False, True])
def test_parallel_sweep_calls_on_point_in_order(keep_results):
    system, simulation = _small("imdd_ook_mzm.yaml", 512)
    seen = []
    s = sweep(system, simulation, "link.spans[0].fiber.length", [10e3, 20e3, 30e3],
              keep_results=keep_results, processes=2,
              on_point=lambda i, v, r: seen.append((i, v, r.metrics[0].q)))
    assert [(i, v) for i, v, _ in seen] == [(0, 10e3), (1, 20e3), (2, 30e3)]
    assert [q for *_, q in seen] == list(s.metric("q"))
    assert (s.results is not None) == keep_results


@pytest.mark.parametrize("processes", [1, 2, 8])
def test_more_processes_than_points(processes):
    system, simulation = _small("imdd_ook_mzm.yaml", 512)
    s = sweep(system, simulation, "link.spans[0].fiber.length", [10e3], processes=processes)
    assert np.isfinite(s.metric("q")).all()


@pytest.mark.parametrize("name", ["coerente_qpsk.yaml", "coerente_dp16qam.yaml"])
@pytest.mark.parametrize("on", [True, False])
def test_information_goes_with_the_key(name, on):
    system, simulation = _small(name, 1024)
    simulation = dataclasses.replace(simulation, mutual_information=on)
    r = run(system, simulation)
    metrics = r.to_dict()["metrics"]["0"]
    assert ("gmi" in metrics) == ("MI =" in r.summary()) == (0 in r.information) == on
    if on:
        assert {k: metrics[k] for k in ("mi", "gmi", "mi_pol", "gmi_pol")} == \
            dataclasses.asdict(r.information[0])


@pytest.mark.parametrize("processes", [1, 2])
@pytest.mark.parametrize("name", ["gmi", "mi"])
def test_sweep_reads_information_fields(processes, name):
    system, simulation = _small("coerente_qpsk.yaml", 512)
    s = sweep(system, simulation, "channels[0].launch_power", [1e-5, 1e-4],
              processes=processes, keep_results=True)
    expected = [getattr(r.information[0], name) for r in s.results]
    assert s.metric(name) == pytest.approx(expected, abs=0)
    assert [p["0"][name] for p in s.to_dict()["metrics"]] == pytest.approx(expected, abs=0)
