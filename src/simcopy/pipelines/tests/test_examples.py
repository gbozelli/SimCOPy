import dataclasses
from functools import cache
from pathlib import Path
import numpy as np
import pytest
from simcopy.config.io import load
from simcopy.config.resolve import resolve
from simcopy.core.signal import Signal
from simcopy.pipelines.runner import run, with_value
from simcopy.validation.base import Severity

EXAMPLES = Path(__file__).resolve().parents[4] / "examples"
SLOW = {"400zr_4ch_75ghz.yaml", "imdd_ook_dml.json", "imdd_ook_dml.yaml"}
IMDD_TX = ["tx.bits", "tx.mapper", "tx.driver"]
COHERENT_TX = ["tx.bits", "tx.mapper", "tx.driver", "tx.laser", "tx.modulator", "tx.power"]
DUAL_TX = ["tx.bits", "tx.mapper", "tx.driver", "tx.laser", "tx.modulator", "tx.pbc", "tx.power"]
WITH_DSP = ["rx.pbs", "rx.lo", "rx.frontend", "rx.cd", "rx.filter", "rx.dsp", "rx.demapper",
            "information", "measure"]
EXPECTED = {
    "400zr_4ch_75ghz.yaml": (4, DUAL_TX[:-1], ["mux", "link.booster", "link.span0.fiber"],
                             ["rx.demux", "rx.pbs", "rx.lo", "rx.frontend", "rx.cd", "rx.adc",
                              "rx.dsp", "rx.aligner", "rx.demapper", "information", "measure"]),
    "coerente_bpsk.yaml": (1, COHERENT_TX, [], ["rx.lo", "rx.frontend", "information", "measure"]),
    "coerente_dp16qam.yaml": (1, DUAL_TX, [], WITH_DSP),
    "coerente_dp64qam.yaml": (1, DUAL_TX, [], WITH_DSP),
    "coerente_qpsk.yaml": (1, COHERENT_TX, [], ["rx.lo", "rx.frontend", "information", "measure"]),
    "imdd_ook_dml.json": (1, IMDD_TX + ["tx.laser"], ["link.span0.fiber"],
                          ["rx.photodiode", "measure"]),
    "imdd_ook_dml.yaml": (1, IMDD_TX + ["tx.laser"], ["link.span0.fiber"],
                          ["rx.photodiode", "measure"]),
    "imdd_ook_mzm.yaml": (1, IMDD_TX + ["tx.modulator"], ["link.span0.fiber"],
                          ["rx.photodiode", "measure"]),
    "imdd_pam4_mzm.yaml": (1, IMDD_TX + ["tx.modulator"], ["link.span0.fiber"],
                           ["rx.photodiode", "measure"]),
    "imdd_wdm_4ch.yaml": (4, IMDD_TX + ["tx.modulator", "tx.power"],
                          ["mux", "link.span0.fiber", "link.span1.fiber", "link.span1.amplifier"],
                          ["rx.demux", "rx.photodiode", "measure"]),
}


def short(name, extra=512):
    system, simulation = load(EXAMPLES / name)
    guard = max(rc.edge_guard_symbols for rc in resolve(system, simulation).channels)
    rate = min(c.symbol_rate for c in system.channels)
    return with_value(system, simulation, "simulation.simulation_window",
                      (2 * guard + extra) / rate)


@cache
def result(name, root_seed=None):
    system, simulation = short(name)
    if root_seed is not None:
        simulation = dataclasses.replace(simulation, root_seed=root_seed)
    return run(system, simulation)


def plain(r):
    return {ch: dataclasses.asdict(m) for ch, m in r.metrics.items()}


def examples():
    for path in sorted(EXAMPLES.glob("*")):
        if path.suffix in (".yaml", ".json"):
            marks = [pytest.mark.slow] if path.name in SLOW else []
            yield pytest.param(path.name, id=path.name, marks=marks)


def test_every_example_is_listed():
    assert sorted(EXPECTED) == sorted(p.name for p in EXAMPLES.glob("*")
                                      if p.suffix in (".yaml", ".json"))


@pytest.mark.parametrize("name", list(examples()))
def test_example_runs_without_errors(name):
    r = result(name)
    assert [v for v in r.violations if v.severity is Severity.ERROR] == []
    assert sorted(r.metrics) == [c.index for c in r.system.channels]


@pytest.mark.parametrize("name", list(examples()))
def test_example_stage_ids(name):
    n, tx, shared, rx = EXPECTED[name]
    expected = ([f"ch{c}.{s}" for c in range(n) for s in tx] + shared
                + [f"ch{c}.{s}" for c in range(n) for s in rx])
    assert result(name).ids == expected


@pytest.mark.parametrize("name", list(examples()))
def test_example_metrics_are_finite(name):
    r = result(name)
    for m in r.metrics.values():
        assert np.isfinite([m.q, m.ber_q, m.ber_counted]).all()
        assert m.q > 0
        assert 0 <= m.errors <= m.n_bits > 0
    for info in r.information.values():
        assert np.isfinite([info.mi, info.gmi]).all()
    assert np.isfinite([r.received_power(c) for c in r.metrics]).all()


@pytest.mark.parametrize("name", list(examples()))
def test_same_seed_gives_the_same_metrics(name):
    system, simulation = short(name)
    assert plain(run(system, simulation)) == plain(result(name))


@pytest.mark.parametrize("name", list(examples()))
@pytest.mark.parametrize("root_seed", [11, 12])
def test_other_root_seed_changes_noise_but_not_bits(name, root_seed):
    base, other = result(name), result(name, root_seed)
    for c in base.system.channels:
        bits = f"ch{c.index}.tx.bits"
        assert np.array_equal(other.output(bits).data, base.output(bits).data)
    received = [s.id for s in base.stages if s.id.endswith(("rx.photodiode", "rx.frontend"))]
    assert all(not np.array_equal(other.output(sid).samples, base.output(sid).samples)
               for sid in received)


@pytest.mark.parametrize("name", list(examples()))
def test_each_signal_knows_its_grid_and_symbol_rate(name):
    r = result(name)
    rates = {c.index: c.symbol_rate for c in r.system.channels}
    for s in r.stages:
        x = s.output
        if not isinstance(x, Signal):
            continue
        if x.grid != r.context.grid:
            assert x.grid.sampling_rate == pytest.approx(x.samples_per_symbol * x.symbol_rate)
        if x.channel_id is not None and x.symbol_rate is not None:
            assert x.symbol_rate == rates[x.channel_id]
        channel, _, rest = s.id.partition(".")
        if rest.startswith("tx."):
            assert x.symbol_rate == rates[int(channel[2:])]

