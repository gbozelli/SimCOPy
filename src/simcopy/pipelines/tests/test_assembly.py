import dataclasses
from pathlib import Path
import pytest
from simcopy.config.io import load
from simcopy.config.resolve import resolve
from simcopy.config.simulation import SimulationConfig
from simcopy.config.channel import (CoherentChannel, CoherentTransmitter, CoherentReceiver,
                                    IMDDChannel, IMDDReceiver, Modulation, Pol, QPSK, QAM16)
from simcopy.config.components import DSPConfig, ADCConfig, OpticalFilterConfig
from simcopy.config.link import LinkConfig, SpanConfig, FiberConfig, AmplifierConfig
from simcopy.config.system import SystemConfig, ConfigError
from simcopy.pipelines.runner import build
from simcopy.validation.base import Severity
from simcopy.validation.rules import validate

EXAMPLES = Path(__file__).parents[4] / "examples"
DEMUX = IMDDReceiver(optical_filter=OpticalFilterConfig(30e9, "supergaussian", 2))


def _coh(i, **kw):
    kw = {"pol": Pol.SP, "modulation": QPSK} | kw
    return CoherentChannel(index=i, symbol_rate=32e9, seed=i, **kw)

def _imdd(i, **kw):
    return IMDDChannel(index=i, symbol_rate=10e9, seed=i, **kw)

def _sys(*channels, booster=None):
    return SystemConfig(channels=channels,
                        link=LinkConfig(spans=(SpanConfig(FiberConfig(20e3)),), booster=booster),
                        channel_spacing=200e9)

def _sim(rate=32e9, sps=16, n_symbols=1024, **kw):
    return SimulationConfig.from_symbols(rate, sps, n_symbols, **kw)

@pytest.mark.parametrize("make, match", [
    (lambda: _coh(0, modulation=Modulation("32QAM", 5)), "32QAM"),
    (lambda: _coh(0, pol=Pol.DP), "pede rx.dsp"),
    (lambda: _coh(0, modulation=QAM16, tx=CoherentTransmitter(pulse="root_raised_cosine")),
     "filtro casado"),
    (lambda: CoherentReceiver(adc=ADCConfig(samples_per_symbol=4), dsp=DSPConfig(mode="blind")),
     "samples_per_symbol = 2"),
    (lambda: _imdd(0, modulation=QPSK), "IMDD"),
    (lambda: AmplifierConfig(mode="fixed_gain"), "gain_db"),
    (lambda: AmplifierConfig(mode="target_output_power"), "output_power"),
    (lambda: AmplifierConfig(output_power=1e-3, saturation_power=1e-2), "fixed_gain"),
])
def test_construction_refuses_what_assembly_refused(make, match):
    with pytest.raises(ConfigError, match=match):
        make()

@pytest.mark.parametrize("system, simulation, validator", [
    (_sys(_coh(0), _imdd(1)), _sim(), "SingleChannelKind"),
    (_sys(_imdd(0), _coh(1), _coh(2)), _sim(), "SingleChannelKind"),
    (_sys(_imdd(0), _imdd(1)), _sim(10e9), "IMDDWDMNeedsDemuxFilter"),
    (_sys(_imdd(0, rx=DEMUX), _imdd(1)), _sim(10e9), "IMDDWDMNeedsDemuxFilter"),
    (_sys(_coh(0, rx=CoherentReceiver(dsp=DSPConfig(mode="blind")))), _sim(sps=15),
     "DSPRateDividesSimulationRate"),
    (_sys(_coh(0)), _sim(sps=15, force_power_of_two=True), "WindowHoldsWholeSymbols"),
])
def test_validation_refuses_what_assembly_refused(system, simulation, validator):
    errors = {v.validator for v in validate(system, simulation) if v.severity is Severity.ERROR}
    assert validator in errors

def _accepted():
    for path in sorted(EXAMPLES.glob("*.yaml")):
        yield pytest.param(*load(path), id=path.stem)
    blind = CoherentReceiver(dsp=DSPConfig(mode="blind"))
    cases = {
        "coherent_sp_without_dsp": (_sys(_coh(0)), _sim()),
        "coherent_dp_blind": (_sys(_coh(0, pol=Pol.DP, modulation=QAM16, rx=blind)), _sim()),
        "coherent_rrc_with_dsp": (_sys(_coh(0, modulation=QAM16, rx=CoherentReceiver(dsp=DSPConfig()),
                                            tx=CoherentTransmitter(pulse="root_raised_cosine"))),
                                  _sim()),
        "coherent_wdm": (_sys(_coh(0, rx=blind), _coh(1, rx=blind)), _sim()),
        "imdd_wdm": (_sys(_imdd(0, rx=DEMUX), _imdd(1, rx=DEMUX)), _sim(10e9, 64)),
        "imdd_booster": (_sys(_imdd(0), booster=AmplifierConfig(mode="fixed_gain", gain_db=10.0,
                                                                saturation_power=1e-2)),
                         _sim(10e9)),
    }
    for name, (system, simulation) in cases.items():
        yield pytest.param(system, simulation, id=name)

@pytest.mark.parametrize("system, simulation", list(_accepted()))
def test_assembly_accepts_what_validation_accepts(system, simulation):
    assert [v for v in validate(system, simulation) if v.severity is Severity.ERROR] == []
    pipeline = build(system, simulation, resolve(system, simulation))
    assert len(pipeline) > 0

@pytest.mark.parametrize("system, simulation", list(_accepted()))
def test_each_channel_maps_and_ends_in_its_meter(system, simulation):
    pipeline = build(system, simulation, resolve(system, simulation))
    ids = [sid for sid, _, _ in pipeline]
    inputs = {sid: i for sid, _, i in pipeline}
    for c in system.channels:
        p = f"ch{c.index}"
        assert inputs[f"{p}.tx.mapper"] == (f"{p}.tx.bits",)
        assert inputs[f"{p}.tx.driver"] == (f"{p}.tx.mapper",)
        assert f"{p}.tx.bits" in inputs[f"{p}.measure"]
        assert ids.index(f"{p}.measure") > max(i for i, sid in enumerate(ids)
                                               if sid.startswith(f"{p}.rx."))
        with_dsp = c.kind == "dcs" and c.rx.dsp is not None
        assert (f"{p}.rx.demapper" in ids) == with_dsp

@pytest.mark.parametrize("system, simulation", list(_accepted()))
@pytest.mark.parametrize("on", [True, False])
def test_information_stage_follows_the_key(system, simulation, on):
    simulation = dataclasses.replace(simulation, mutual_information=on)
    pipeline = build(system, simulation, resolve(system, simulation))
    ids = [sid for sid, _, _ in pipeline]
    inputs = {sid: i for sid, _, i in pipeline}
    for c in system.channels:
        p = f"ch{c.index}"
        assert (f"{p}.information" in ids) == (on and c.kind == "dcs")
        if f"{p}.information" in ids:
            assert ids.index(f"{p}.information") == ids.index(f"{p}.measure") - 1
            assert inputs[f"{p}.information"][1] == f"{p}.tx.bits"
            source = inputs[f"{p}.information"][0]
            if c.rx.dsp is not None:
                assert source == inputs[f"{p}.rx.demapper"][0]
