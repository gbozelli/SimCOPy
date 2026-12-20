import dataclasses
from pathlib import Path
import pytest
from simcopy.config.io import load
from simcopy.config.resolve import resolve
from simcopy.core.context import SimContext
from simcopy.core.device import gpu_available
from simcopy.pipelines.runner import _execute, build, prune, run, with_value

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


def channel_of(sid):
    return int(sid[2:sid.index(".")]) if sid.startswith("ch") else None


@pytest.mark.parametrize("name", ["imdd_wdm_4ch.yaml", "400zr_4ch_75ghz.yaml"])
@pytest.mark.parametrize("channels", [(0,), (2,), (3, 1), (0, 1, 2, 3)])
def test_prune_keeps_the_channels_and_what_they_need(name, channels):
    system, simulation = scenario(name, 1024)
    full = build(system, simulation, resolve(system, simulation))
    kept = prune(full, channels)
    ids = [sid for sid, _, _ in kept]
    assert ids == [sid for sid, _, _ in full if sid in set(ids)]
    assert all(i in ids for _, _, inputs in kept for i in inputs)
    assert sorted(sid for sid in ids if sid.endswith(".measure")) == \
        sorted(f"ch{i}.measure" for i in channels)


@pytest.mark.parametrize("name", ["imdd_wdm_4ch.yaml", "400zr_4ch_75ghz.yaml"])
@pytest.mark.parametrize("channels", [(0,), (2,), (3, 1)])
def test_prune_drops_only_receivers_of_other_channels(name, channels):
    system, simulation = scenario(name, 1024)
    full = build(system, simulation, resolve(system, simulation))
    kept = {sid for sid, _, _ in prune(full, channels)}
    dropped = {sid for sid, _, _ in full} - kept
    assert dropped
    assert all(channel_of(sid) not in channels for sid in dropped)
    assert {channel_of(sid) for sid in kept} >= {c.index for c in system.channels}


@pytest.mark.parametrize("name", ["imdd_wdm_4ch.yaml", "coerente_qpsk.yaml"])
@pytest.mark.parametrize("threads", [1, 4])
def test_prune_without_channels_keeps_the_pipeline(name, threads):
    system, simulation = scenario(name, 1024, ("simulation.threads", threads))
    full = build(system, dataclasses.replace(simulation, measured_channels=None),
                 resolve(system, simulation))
    assert prune(full, None) is full


@pytest.mark.parametrize("name, n_symbols", [("imdd_wdm_4ch.yaml", 1024),
                                             pytest.param("400zr_4ch_75ghz.yaml", 2048, marks=pytest.mark.slow)])
@pytest.mark.parametrize("channels", [(0,), (2,), (3, 1)])
@pytest.mark.parametrize("threads", [1, 4])
def test_measured_channels_match_the_full_run(name, n_symbols, channels, threads):
    system, simulation = scenario(name, n_symbols, ("simulation.threads", threads))
    full = plain(run(system, simulation).metrics)
    part = run(system, dataclasses.replace(simulation, measured_channels=channels))
    assert plain(part.metrics) == {ch: full[ch] for ch in sorted(channels)}


@pytest.mark.parametrize("name, n_symbols", [("imdd_wdm_4ch.yaml", 1024),
                                             pytest.param("400zr_4ch_75ghz.yaml", 2048, marks=pytest.mark.slow),
                                             ("coerente_dp64qam.yaml", 2048)])
@pytest.mark.parametrize("threads", [2, 3, 16])
def test_threads_do_not_change_the_result(name, n_symbols, threads):
    system, simulation = scenario(name, n_symbols)
    one = run(system, dataclasses.replace(simulation, threads=1))
    many = run(system, dataclasses.replace(simulation, threads=threads))
    assert many.ids == one.ids
    assert plain(many.metrics) == plain(one.metrics)


@pytest.mark.parametrize("name, n_symbols", [("imdd_wdm_4ch.yaml", 1024),
                                             pytest.param("400zr_4ch_75ghz.yaml", 2048, marks=pytest.mark.slow)])
@pytest.mark.parametrize("threads", [1, 4])
def test_threads_reuse_the_previous_result(name, n_symbols, threads):
    system, simulation = scenario(name, n_symbols, ("simulation.threads", threads))
    first = run(system, simulation)
    again = run(system, simulation, first)
    assert all(s.reused for s in again.stages)
    assert plain(again.metrics) == plain(first.metrics)


@pytest.mark.parametrize("threads", [1, 4])
@pytest.mark.parametrize("missing", ["x", "y"])
def test_stage_without_input_is_refused(threads, missing):
    pipeline = [("a", lambda x, ctx: 1, ()), ("b", lambda x, ctx: x + 1, (missing,))]
    with pytest.raises(KeyError, match=missing):
        _execute(pipeline, SimContext(grid=None, root_seed=0), {}, threads)



@pytest.mark.parametrize("device", ["cpu", pytest.param("gpu", marks=pytest.mark.skipif(
    not gpu_available(), reason="sem GPU CUDA ou sem CuPy"))])
@pytest.mark.parametrize("threads", [1, 4])
def test_context_carries_the_device(device, threads):
    system, simulation = scenario("imdd_wdm_4ch.yaml", 512, ("simulation.device", device),
                                  ("simulation.threads", threads))
    assert run(system, simulation).context.device == device


@pytest.mark.skipif(not gpu_available(), reason="sem GPU CUDA ou sem CuPy")
@pytest.mark.parametrize("name, n_symbols", [("imdd_wdm_4ch.yaml", 1024),
                                             ("coerente_dp16qam.yaml", 2048)])
@pytest.mark.parametrize("threads", [1, 4])
def test_changing_the_device_runs_everything_again(name, n_symbols, threads):
    system, simulation = scenario(name, n_symbols, ("simulation.threads", threads))
    first = run(system, simulation)
    _, on_gpu = with_value(system, simulation, "simulation.device", "gpu")
    assert not any(s.reused for s in run(system, on_gpu, first).stages)
