from dataclasses import replace
from pathlib import Path
import pytest
from simcopy.config.io import load
from simcopy.config.resolve import resolve
from simcopy.config.simulation import SimulationConfig
from simcopy.config.channel import (CoherentChannel, CoherentTransmitter, CoherentReceiver, Pol,
                                    IMDDChannel, IMDDReceiver)
from simcopy.config.components import DSPConfig, ADCConfig, OpticalFilterConfig
from simcopy.config.link import LinkConfig, SpanConfig, FiberConfig, AmplifierConfig
from simcopy.config.system import SystemConfig
from simcopy.validation import rules
from simcopy.validation.base import Severity, Violation, ValidationFailed

EXAMPLES = Path(__file__).parents[4] / "examples"


def _coh(i, rate=32e9, rolloff=0.18, adc_sps=2, dsp=DSPConfig(), pol=Pol.DP, **rx):
    return CoherentChannel(index=i, symbol_rate=rate, seed=i, pol=pol,
                           tx=CoherentTransmitter(rolloff=rolloff),
                           rx=CoherentReceiver(adc=ADCConfig(samples_per_symbol=adc_sps),
                                               dsp=dsp, **rx))

def _imdd(i, rate=10e9, **kw):
    return IMDDChannel(index=i, symbol_rate=rate, seed=i, **kw)

def _sys(*chans, lengths=(80e3,), spacing=75e9, booster=None, amplifiers=None, n2=2.6e-20):
    amps = amplifiers or (None,) * len(lengths)
    spans = tuple(SpanConfig(FiberConfig(L, n2=n2), a) for L, a in zip(lengths, amps))
    return SystemConfig(channels=chans, link=LinkConfig(spans=spans, booster=booster),
                        channel_spacing=spacing)

def _sim(rate, sps=16, n_symbols=1024, **kw):
    return SimulationConfig.from_symbols(rate, sps, n_symbols, **kw)

def _run(rule, system, sim):
    return rule(system, sim, resolve(system, sim))

def _indices(violations):
    return [int(v.message.split()[1].rstrip(":")) for v in violations]

def _target(power):
    return AmplifierConfig(mode="target_output_power", output_power=power)

@pytest.mark.parametrize("rates, spacing, sps, margin, n_errors", [
    ((32e9,), 75e9, 2, 1.2, 0),
    ((32e9,), 75e9, 1, 1.2, 1),
    ((32e9,), 75e9, 2, 2.0, 1),
    ((32e9,) * 4, 75e9, 8, 1.2, 1),
    ((32e9,) * 4, 75e9, 16, 1.2, 0),
    ((32e9,) * 4, 50e9, 8, 1.2, 0),
])
def test_nyquist(rates, spacing, sps, margin, n_errors):
    s = _sys(*(_coh(i, r) for i, r in enumerate(rates)), spacing=spacing)
    out = _run(rules.nyquist_satisfied, s, _sim(rates[0], sps, broadening_margin=margin))
    assert [(v.validator, v.severity) for v in out] == \
        [("RequiresNyquistSatisfied", Severity.ERROR)] * n_errors

@pytest.mark.parametrize("rates, sampling_rate, indices", [
    ((32e9,), 512e9, []),
    ((32e9,), 500e9, [0]),
    ((59.84e9,), 957.44e9, []),
    ((32e9, 16e9), 512e9, []),
    ((32e9, 24e9), 512e9, [1]),
    ((30e9, 24e9), 500e9, [0, 1]),
])
def test_integer_samples_per_symbol(rates, sampling_rate, indices):
    s = _sys(*(_coh(i, r) for i, r in enumerate(rates)))
    out = _run(rules.integer_samples_per_symbol, s,
               replace(_sim(rates[0]), sampling_rate=sampling_rate))
    assert {v.severity for v in out} <= {Severity.ERROR}
    assert _indices(out) == indices

@pytest.mark.parametrize("rate, rolloff, spacing, n_channels, n_warnings", [
    (32e9, 0.18, 75e9, 4, 0),
    (64e9, 0.18, 75e9, 1, 0),
    (64e9, 0.18, 75e9, 2, 1),
    (64e9, 0.18, 75e9, 4, 3),
    (60e9, 0.18, 75e9, 4, 0),
    (64e9, 0.10, 75e9, 2, 0),
    (32e9, 0.18, 37.5e9, 3, 2),
])
def test_channels_do_not_overlap(rate, rolloff, spacing, n_channels, n_warnings):
    s = _sys(*(_coh(i, rate, rolloff) for i in range(n_channels)), spacing=spacing)
    out = _run(rules.channels_do_not_overlap, s, _sim(rate))
    assert [(v.validator, v.severity) for v in out] == \
        [("ChannelsDoNotOverlap", Severity.WARNING)] * n_warnings

@pytest.mark.parametrize("n_symbols, sps, power_of_two, n_warnings", [
    (1024, 16, True, 0),
    (1000, 16, True, 0),
    (1000, 16, False, 1),
    (1024, 16, False, 0),
    (1000, 8, False, 1),
    (4096, 4, False, 0),
])
def test_fft_size_is_efficient(n_symbols, sps, power_of_two, n_warnings):
    s = _sys(_coh(0))
    out = _run(rules.fft_size_is_efficient, s,
               _sim(32e9, sps, n_symbols, force_power_of_two=power_of_two))
    assert [(v.validator, v.severity) for v in out] == \
        [("FFTSizeIsEfficient", Severity.WARNING)] * n_warnings

@pytest.mark.parametrize("launch_power, step, n2, n_spans, n_warnings", [
    (None, 5e3, 2.6e-20, 1, 0),
    (1e-3, 5e3, 2.6e-20, 1, 0),
    (15e-3, 5e3, 2.6e-20, 1, 0),
    (15.5e-3, 5e3, 2.6e-20, 1, 1),
    (15.5e-3, 1e3, 2.6e-20, 1, 0),
    (0.1, 5e3, 2.6e-20, 2, 2),
    (0.1, 5e3, 0.0, 1, 0),
])
def test_ssfm_step_resolves_nonlinearity(launch_power, step, n2, n_spans, n_warnings):
    s = _sys(_imdd(0, launch_power=launch_power), lengths=(80e3,) * n_spans, n2=n2)
    out = _run(rules.ssfm_step_resolves_nonlinearity, s, _sim(10e9, ssfm_max_step=step))
    assert [(v.validator, v.severity) for v in out] == \
        [("SSFMStepResolvesNonlinearity", Severity.WARNING)] * n_warnings

@pytest.mark.parametrize("rates, n_symbols, indices", [
    ((10e9,), 1024, []),
    ((10e9,), 1000, []),
    ((10e9,), 512, [0]),
    ((32e9, 16e9), 1024, [1]),
    ((32e9, 16e9), 2048, []),
    ((32e9, 32e9), 512, [0, 1]),
])
def test_window_fits_symbols(rates, n_symbols, indices):
    s = _sys(*(_coh(i, r) for i, r in enumerate(rates)))
    out = _run(rules.window_fits_symbols, s, _sim(rates[0], 16, n_symbols))
    assert {v.severity for v in out} <= {Severity.WARNING}
    assert _indices(out) == indices

@pytest.mark.parametrize("grid_sps, mode, adc_sps, indices", [
    (16, "blind", 2, []),
    (8, "blind", 2, []),
    (6, "blind", 2, []),
    (15, "blind", 2, [0]),
    (9, "blind", 2, [0]),
    (15, "data_aided", 2, []),
    (16, "data_aided", 3, []),
])
def test_dsp_rate_divides_simulation_rate(grid_sps, mode, adc_sps, indices):
    s = _sys(_coh(0, adc_sps=adc_sps, dsp=DSPConfig(mode=mode)))
    out = _run(rules.dsp_rate_divides_simulation_rate, s, _sim(32e9, grid_sps))
    assert {v.severity for v in out} <= {Severity.ERROR}
    assert _indices(out) == indices

@pytest.mark.parametrize("grid_sps", [15, 9])
def test_dsp_rate_ignores_imdd(grid_sps):
    s = _sys(_imdd(0))
    assert _run(rules.dsp_rate_divides_simulation_rate, s, _sim(10e9, grid_sps)) == []

@pytest.mark.parametrize("n_symbols, severities", [
    (1024, []),
    (140, []),
    (139, [Severity.WARNING]),
    (42, [Severity.WARNING]),
    (41, [Severity.ERROR]),
    (32, [Severity.ERROR]),
])
def test_edge_guard_fits_window(n_symbols, severities):
    s = _sys(_imdd(0))
    sim = _sim(10e9, 16, n_symbols, force_power_of_two=False)
    out = _run(rules.edge_guard_fits_window, s, sim)
    assert resolve(s, sim).channels[0].edge_guard_symbols == 20
    assert [(v.validator, v.severity) for v in out] == \
        [("EdgeGuardFitsWindow", sev) for sev in severities]

@pytest.mark.parametrize("n_symbols", [32, 41, 1024])
def test_edge_guard_ignores_coherent(n_symbols):
    s = _sys(_coh(0))
    sim = _sim(32e9, 16, n_symbols, force_power_of_two=False)
    assert _run(rules.edge_guard_fits_window, s, sim) == []

@pytest.mark.parametrize("seeds, n_warnings", [
    ((5,), 0),
    ((0, 1, 2), 0),
    ((0, 0), 1),
    ((0, 0, 0), 2),
    ((1, 2, 1), 1),
    ((3, 3, 4, 4), 2),
])
def test_channel_seeds_are_distinct(seeds, n_warnings):
    s = _sys(*(replace(_imdd(i), seed=seed) for i, seed in enumerate(seeds)))
    out = _run(rules.channel_seeds_are_distinct, s, _sim(10e9))
    assert [(v.validator, v.severity) for v in out] == \
        [("ChannelSeedsAreDistinct", Severity.WARNING)] * n_warnings

@pytest.mark.parametrize("lo_source, lo_offset, dsp, indices", [
    ("free", 500e6, None, [0]),
    ("free", 0.0, None, [0]),
    ("tx_laser", 500e6, None, [0]),
    ("tx_laser", 0.0, None, []),
    ("free", 500e6, DSPConfig(), []),
    ("free", 500e6, DSPConfig(mode="blind"), []),
])
def test_coherent_needs_carrier_recovery(lo_source, lo_offset, dsp, indices):
    s = _sys(_coh(0, dsp=dsp, pol=Pol.SP, lo_source=lo_source, lo_frequency_offset=lo_offset))
    out = _run(rules.coherent_needs_carrier_recovery, s, _sim(32e9))
    assert {v.severity for v in out} <= {Severity.WARNING}
    assert _indices(out) == indices

@pytest.mark.parametrize("rate", [32e9, 59.84e9])
def test_default_coherent_channel_has_no_errors(rate):
    s = _sys(CoherentChannel(index=0, symbol_rate=rate, seed=0,
                             rx=CoherentReceiver(dsp=DSPConfig())))
    out = rules.validate(s, _sim(rate))
    assert [v for v in out if v.severity is Severity.ERROR] == []

@pytest.mark.parametrize("sps, power_of_two, indices", [
    (16, True, []),
    (16, False, []),
    (15, False, []),
    (12, False, []),
    (15, True, [0]),
    (12, True, [0]),
])
@pytest.mark.parametrize("rate", [32e9, 59.84e9])
def test_window_holds_whole_symbols(sps, power_of_two, indices, rate):
    s = _sys(_coh(0, rate))
    out = _run(rules.window_holds_whole_symbols, s,
               _sim(rate, sps, 1000, force_power_of_two=power_of_two))
    assert {v.severity for v in out} <= {Severity.ERROR}
    assert _indices(out) == indices

@pytest.mark.parametrize("sps, power_of_two", [(15, True), (12, True), (16, False)])
def test_window_holds_whole_symbols_ignores_imdd(sps, power_of_two):
    s = _sys(_imdd(0))
    sim = _sim(10e9, sps, 1000, force_power_of_two=power_of_two)
    assert _run(rules.window_holds_whole_symbols, s, sim) == []

@pytest.mark.parametrize("channels, n_errors", [
    ((_coh(0),), 0),
    ((_coh(0), _coh(1)), 0),
    ((_imdd(0),), 0),
    ((_imdd(0), _imdd(1)), 0),
    ((_coh(0), _imdd(1)), 1),
    ((_imdd(0), _imdd(1), _coh(2)), 1),
])
def test_single_channel_kind(channels, n_errors):
    s = _sys(*channels, spacing=200e9)
    out = _run(rules.single_channel_kind, s, _sim(32e9))
    assert [(v.validator, v.severity) for v in out] == \
        [("SingleChannelKind", Severity.ERROR)] * n_errors

DEMUX = IMDDReceiver(optical_filter=OpticalFilterConfig(30e9, "supergaussian", 2))

@pytest.mark.parametrize("filters, indices", [
    ((None,), []),
    ((DEMUX,), []),
    ((None, None), [0, 1]),
    ((DEMUX, DEMUX), []),
    ((DEMUX, None, DEMUX), [1]),
])
@pytest.mark.parametrize("rate", [10e9, 25e9])
def test_imdd_wdm_needs_demux_filter(filters, indices, rate):
    s = _sys(*(_imdd(i, rate, **({"rx": rx} if rx else {})) for i, rx in enumerate(filters)),
             spacing=100e9)
    out = _run(rules.imdd_wdm_needs_demux_filter, s, _sim(rate))
    assert {v.severity for v in out} <= {Severity.ERROR}
    assert _indices(out) == indices

@pytest.mark.parametrize("dsp, fraction, n_warnings", [
    (DSPConfig(mode="blind"), 0.10, 0),
    (DSPConfig(mode="blind"), 0.13, 1),
    (DSPConfig(mode="blind"), -0.13, 1),
    (DSPConfig(frequency_offset=True), 0.05, 0),
    (DSPConfig(frequency_offset=True), 0.07, 1),
    (DSPConfig(frequency_offset=True), -0.07, 1),
    (DSPConfig(mode="blind", frequency_offset=True), 0.07, 1),
    (DSPConfig(), 0.5, 0),
    (None, 0.5, 0),
])
@pytest.mark.parametrize("rate", [32e9, 59.84e9])
def test_lo_offset_within_estimator(dsp, fraction, n_warnings, rate):
    s = _sys(_coh(0, rate, dsp=dsp, pol=Pol.SP, lo_frequency_offset=fraction * rate))
    out = _run(rules.lo_offset_within_estimator, s, _sim(rate))
    assert [(v.validator, v.severity) for v in out] == \
        [("LOOffsetWithinEstimator", Severity.WARNING)] * n_warnings

@pytest.mark.parametrize("channel, lengths, n_warnings", [
    (_imdd(0, launch_power=10e-3), (80e3,), 1),
    (_imdd(0, launch_power=10e-3), (20e3,), 1),
    (_imdd(0, launch_power=10e-3), (10e3,), 0),
    (_imdd(0, launch_power=5e-3), (80e3,), 0),
    (_imdd(0, launch_power=1e-3), (80e3,), 0),
    (_imdd(0), (80e3,), 0),
    (_imdd(0, launch_power=10e-3), (), 0),
    (replace(_coh(0), launch_power=10e-3), (80e3,), 0),
])
def test_imdd_power_below_brillouin(channel, lengths, n_warnings):
    s = _sys(channel, lengths=lengths)
    out = _run(rules.imdd_power_below_brillouin, s, _sim(channel.symbol_rate))
    assert [(v.validator, v.severity) for v in out] == \
        [("IMDDPowerBelowBrillouin", Severity.WARNING)] * n_warnings

@pytest.mark.parametrize("booster, launch_power, n_warnings", [
    (_target(10e-3), 1e-3, 1),
    (_target(10e-3), None, 1),
    (_target(1e-3), 10e-3, 0),
    (AmplifierConfig(mode="fixed_gain", gain_db=10.0), 10e-3, 0),
])
def test_brillouin_uses_booster_power(booster, launch_power, n_warnings):
    s = _sys(_imdd(0, launch_power=launch_power), booster=booster)
    out = _run(rules.imdd_power_below_brillouin, s, _sim(10e9))
    assert len(out) == n_warnings

@pytest.mark.parametrize("amplifiers, n_warnings", [
    ((_target(10e-3), None), 1),
    ((_target(1e-3), None), 0),
    ((None, _target(10e-3)), 0),
    ((_target(10e-3), _target(10e-3)), 1),
])
def test_brillouin_checks_amplifiers_between_spans(amplifiers, n_warnings):
    s = _sys(_imdd(0), lengths=(80e3, 80e3), amplifiers=amplifiers)
    out = _run(rules.imdd_power_below_brillouin, s, _sim(10e9))
    assert len(out) == n_warnings

@pytest.mark.parametrize("file", sorted(p.name for p in EXAMPLES.glob("*.yaml")))
def test_examples_are_valid(file):
    assert rules.validate(*load(EXAMPLES / file)) == []

@pytest.mark.parametrize("n_symbols", [256, 512])
def test_validate_collects_every_violation(n_symbols):
    s = _sys(_coh(0, dsp=DSPConfig(mode="blind")), replace(_coh(1), seed=0), spacing=75e9)
    found = {v.validator for v in rules.validate(s, _sim(32e9, 15, n_symbols))}
    assert {"DSPRateDividesSimulationRate", "ChannelSeedsAreDistinct", "WindowFitsSymbols"} <= found

@pytest.mark.parametrize("grid_sps, raises", [(15, True), (9, True), (16, False), (8, False)])
def test_validate_raise_on_error(grid_sps, raises):
    s = _sys(_coh(0, dsp=DSPConfig(mode="blind")))
    sim = _sim(32e9, grid_sps, 512)
    if raises:
        with pytest.raises(ValidationFailed) as e:
            rules.validate(s, sim, raise_on_error=True)
        assert "DSPRateDividesSimulationRate" in {v.validator for v in e.value.violations}
    else:
        out = rules.validate(s, sim, raise_on_error=True)
        assert {v.validator for v in out} == {"WindowFitsSymbols"}

@pytest.mark.parametrize("rates", [(10e9, 400e9), (10e9, 1e12)])
def test_validate_reports_channel_faster_than_grid(rates):
    s = _sys(*(_coh(i, r) for i, r in enumerate(rates)), spacing=1e12)
    found = {v.validator for v in rules.validate(s, _sim(rates[0]))}
    assert "RequiresNyquistSatisfied" in found

@pytest.mark.parametrize("severity, suggestion", [
    (Severity.ERROR, None),
    (Severity.ERROR, "faca isso"),
    (Severity.WARNING, None),
    (Severity.WARNING, "faca aquilo"),
])
def test_violation_str(severity, suggestion):
    text = str(Violation("SomeRule", severity, "mensagem", suggestion))
    assert text.startswith(f"{severity.value}  [SomeRule]")
    assert "mensagem" in text
    assert ("Sugestao" in text) == (suggestion is not None)
