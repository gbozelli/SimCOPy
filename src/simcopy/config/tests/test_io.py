from operator import attrgetter
from pathlib import Path
import pytest
import yaml
from simcopy.config.io import load, _num, _center_frequency, _laser
from simcopy.config.channel import (CoherentChannel, CoherentReceiver, IMDDChannel,
                                    DirectModulation, ExternalModulation, Pol, PAM4, QPSK)
from simcopy.config.components import DSPConfig
from simcopy.config.link import FiberConfig, LinkConfig, SpanConfig
from simcopy.config.simulation import SimulationConfig
from simcopy.config.system import ConfigError, SystemConfig
from simcopy.core.units import C_LIGHT, dbm_to_w, pmd_ps_sqrt_km_to_si

DATA = Path(__file__).parent / "test_files_yaml"

MINIMAL = {
    "system": {
        "channels": [{"index": 0, "kind": "dcs", "modulation": "16QAM", "pol": "SP",
                      "symbol_rate": 59.84e9, "seed": 0}],
        "link": {"spans": [{"fiber": {"length": 80e3}}]},
    },
    "simulation": {"samples_per_symbol": 16, "n_symbols": 1024},
}

ANCHORS = """
defaults:
  tx: &tx {laser: {power: 1.0e-3, linewidth: 500.0e3}, rolloff: 0.18}
system:
  channels:
    - {index: 0, kind: dcs, modulation: 16QAM, pol: SP, symbol_rate: 59.84e9, seed: 0, tx: *tx}
    - index: 1
      kind: dcs
      modulation: 16QAM
      pol: SP
      symbol_rate: 59.84e9
      seed: 1
      tx:
        <<: *tx
        laser: {power: 2.0e-3, linewidth: 100.0e3}
  link:
    spans: [{fiber: {length: 80.0e3}}]
simulation: {samples_per_symbol: 16, n_symbols: 1024}
"""


def _write(tmp_path, cfg):
    p = tmp_path / "c.yaml"
    p.write_text(yaml.safe_dump(cfg), encoding="utf-8")
    return load(p)

def _with(cfg, path, value):
    """Copia `cfg` trocando o valor em `path` (lista de chaves e índices)."""
    out = yaml.safe_load(yaml.safe_dump(cfg))
    d = out
    for k in path[:-1]:
        d = d[k]
    d[path[-1]] = value
    return out

@pytest.mark.parametrize("x, key, exp", [
    ("59.84e9", None, 59.84e9),
    ("1e-3", None, 1e-3),
    ("-2.5", None, -2.5),
    ("16QAM", None, "16QAM"),
    ("DP", None, "DP"),
    (75e9, None, 75e9),
    ("1024", "n_symbols", 1024),
    (16.0, "samples_per_symbol", 16),
    ("7", "root_seed", 7),
])
def test_num_scalars(x, key, exp):
    out = _num(x, key)
    assert out == exp
    assert type(out) is type(exp)

@pytest.mark.parametrize("x, exp", [
    (["59.84e9", "1e3"], [59.84e9, 1e3]),
    ({"symbol_rate": "59.84e9", "modulation": "QPSK"}, {"symbol_rate": 59.84e9, "modulation": "QPSK"}),
    ({"a": {"n_symbols": "1024", "b": ["2e3"]}}, {"a": {"n_symbols": 1024, "b": [2e3]}}),
])
def test_num_nested(x, exp):
    assert _num(x) == exp

@pytest.mark.parametrize("section, exp", [
    ({}, 193.7e12),
    ({"center_frequency": 193.4e12}, 193.4e12),
    ({"center_wavelength": 1550e-9}, C_LIGHT / 1550e-9),
    ({"center_frequency": C_LIGHT / 1550e-9, "center_wavelength": 1550e-9}, C_LIGHT / 1550e-9),
    ({"center_frequency": 193.7e12, "center_wavelength": C_LIGHT / 193.7e12}, 193.7e12),
])
def test_center_frequency(section, exp):
    f = _center_frequency(section).get("center_frequency", SystemConfig.center_frequency)
    assert f == pytest.approx(exp, abs=0, rel=1e-12)

@pytest.mark.parametrize("frequency, wavelength", [
    (193.7e12, 1550e-9),
    (193.4e12, 1547e-9),
    (191.0e12, 1550e-9),
])
def test_center_frequency_refuses_incoherent(frequency, wavelength):
    with pytest.raises(ConfigError, match="nao sao coerentes"):
        _center_frequency({"center_frequency": frequency, "center_wavelength": wavelength})

@pytest.mark.parametrize("d, power, linewidth", [
    (None, 1e-3, 500e3),
    ({}, 1e-3, 500e3),
    ({"power": 2e-3}, 2e-3, 500e3),
    ({"power_dbm": 0.0}, 1e-3, 500e3),
    ({"power_dbm": 3.0, "linewidth": 100e3}, dbm_to_w(3.0), 100e3),
    ({"power_dbm": -10.0, "linewidth": 1e6}, 1e-4, 1e6),
])
def test_laser_power_in_w_or_dbm(d, power, linewidth):
    laser = _laser(d)
    assert laser.power == pytest.approx(power, abs=0, rel=1e-12)
    assert laser.linewidth == linewidth

@pytest.mark.parametrize("power, power_dbm", [
    (1e-3, 0.0),
    (2e-3, 3.0),
    (0.0, -10.0),
])
def test_laser_refuses_power_twice(power, power_dbm):
    with pytest.raises(ConfigError, match="nao os dois"):
        _laser({"power": power, "power_dbm": power_dbm})

@pytest.mark.parametrize("path, exp", [
    ("index", 0),
    ("symbol_rate", 32e9),
    ("seed", 1234),
    ("modulation.name", "QPSK"),
    ("pol.name", "SP"),
    ("launch_power", dbm_to_w(3.0)),
    ("tx.laser.power", 2e-3),
    ("tx.laser.linewidth", 100e3),
    ("tx.mzm.insertion_loss_db", 5.0),
    ("tx.mzm.extinction_ratio_db", 25.0),
    ("tx.mzm.s21_bandwidth", 30e9),
    ("tx.mzm.s21_order", 4),
    ("tx.iq.phase_imbalance_deg", 5.0),
    ("tx.iq.skew", 1e-12),
    ("tx.iq.gain_imbalance_db", 0.5),
    ("tx.rolloff", 0.25),
    ("tx.drive_depth", 0.8),
    ("tx.predistortion", False),
    ("tx.pulse", "root_raised_cosine"),
    ("tx.pbc.angle_deg", 2.0),
    ("tx.pbc.extinction_ratio_db", 30.0),
    ("tx.pbc.insertion_loss_db", 0.5),
    ("rx.pbs.angle_deg", 45.0),
    ("rx.pbs.extinction_ratio_db", 25.0),
    ("rx.pbs.insertion_loss_db", 0.8),
    ("rx.lo.power", 5e-3),
    ("rx.lo.linewidth", 200e3),
    ("rx.lo_source", "free"),
    ("rx.lo_frequency_offset", 100e6),
    ("rx.optical_bandwidth", 50e9),
    ("rx.optical_filter_order", 4),
    ("rx.photodiode.responsivity", 0.8),
    ("rx.photodiode.dark_current", 1e-9),
    ("rx.adc.samples_per_symbol", 2),
    ("rx.adc.resolution_bits", 8),
    ("rx.adc.full_scale_rms", 3.0),
    ("rx.dsp.mode", "blind"),
    ("rx.dsp.equalizer_taps", 9),
    ("rx.dsp.phase_window", 43),
])
def test_full_coherent_channel(path, exp):
    system, _ = load(DATA / "config_test.yaml")
    assert attrgetter(path)(system.channels[0]) == pytest.approx(exp, abs=0, rel=1e-12)

@pytest.mark.parametrize("path, exp", [
    ("center_frequency", 193.4e12),
    ("channel_spacing", 100e9),
    ("mux.insertion_loss_db", 3.0),
    ("mux.optical_filter.bandwidth", 80e9),
    ("mux.optical_filter.filter_type", "supergaussian"),
    ("mux.optical_filter.filter_order", 2),
    ("link.booster.mode", "fixed_gain"),
    ("link.booster.gain_db", 10.0),
    ("link.booster.noise_figure_db", 4.0),
    ("link.spans[0].fiber.length", 80e3),
    ("link.spans[0].fiber.attenuation", 0.22e-3),
    ("link.spans[0].fiber.dispersion", 17e-6),
    ("link.spans[0].fiber.n2", 2.5e-20),
    ("link.spans[0].fiber.effective_area", 85e-12),
    ("link.spans[0].fiber.dispersion_slope", 0.08e3),
    ("link.spans[0].fiber.birefringence.pmd_coefficient", pmd_ps_sqrt_km_to_si(0.2)),
    ("link.spans[0].fiber.birefringence.correlation_length", 100.0),
    ("link.spans[0].fiber.birefringence.enabled", False),
    ("link.spans[0].amplifier.mode", "target_output_power"),
    ("link.spans[0].amplifier.output_power", 1e-3),
    ("link.spans[0].amplifier.noise_figure_db", 6.0),
])
def test_full_system(path, exp):
    system, _ = load(DATA / "config_test.yaml")
    head, _, rest = path.partition("[0].")
    obj = attrgetter(head)(system)[0] if rest else system
    assert attrgetter(rest or path)(obj) == pytest.approx(exp, abs=0, rel=1e-12)

@pytest.mark.parametrize("path, exp", [
    ("sampling_rate", 32e9 * 8),
    ("simulation_window", 2048 / 32e9),
    ("root_seed", 7),
    ("force_power_of_two", False),
    ("ssfm_max_step", 1e3),
    ("ssfm_max_phase_change_deg", 0.2),
    ("ssfm_local_error", 1e-5),
    ("broadening_margin", 1.5),
    ("shot_noise", False),
    ("thermal_noise", False),
    ("mutual_information", False),
    ("precision", "single"),
    ("device", "gpu"),
    ("fft", "mkl"),
    ("measured_channels", (0,)),
    ("threads", 2),
])
def test_full_simulation(path, exp):
    _, simulation = load(DATA / "config_test.yaml")
    assert attrgetter(path)(simulation) == pytest.approx(exp, abs=0, rel=1e-12)

@pytest.mark.parametrize("path", [
    "launch_power",
    "tx.laser",
    "tx.mzm",
    "tx.iq",
    "tx.rolloff",
    "tx.drive_depth",
    "tx.predistortion",
    "tx.pulse",
    "rx.lo",
    "rx.lo_source",
    "rx.lo_frequency_offset",
    "rx.optical_bandwidth",
    "rx.optical_filter_order",
    "rx.photodiode",
    "rx.adc",
    "rx.dsp",
    "tx.pbc",
    "rx.pbs",
])
def test_minimal_coherent_channel_uses_defaults(path):
    system, _ = load(DATA / "coerente_minimo.yaml")
    default = CoherentChannel(index=0, symbol_rate=59.84e9, seed=0, pol=Pol.SP)
    assert attrgetter(path)(system.channels[0]) == attrgetter(path)(default)

@pytest.mark.parametrize("path, exp", [
    ("index", 2),
    ("modulation.name", "PAM4"),
    ("pol.name", "SP"),
    ("launch_power", 1e-3),
    ("tx.rolloff", 0.3),
    ("tx.driver.filter_type", "bessel"),
    ("tx.driver.filter_order", 5),
    ("tx.driver.bandwidth_factor", 0.8),
    ("tx.frontend.scheme", "external"),
    ("tx.frontend.drive_amplitude", 0.2),
    ("tx.frontend.laser.power", dbm_to_w(3.0)),
    ("tx.frontend.laser.linewidth", 100e3),
    ("tx.frontend.mzm.vpi", 3.14),
    ("tx.frontend.mzm.vbias", 1.57),
    ("rx.photodiode.responsivity", 0.9),
    ("rx.adc.samples_per_symbol", 4),
    ("rx.adc.resolution_bits", 8),
    ("rx.optical_filter.bandwidth", 40e9),
    ("rx.optical_filter.filter_type", "rectangular"),
])
def test_imdd_external_modulation(path, exp):
    system, _ = load(DATA / "imdd_externa.yaml")
    assert isinstance(system.channels[0], IMDDChannel)
    assert isinstance(system.channels[0].tx.frontend, ExternalModulation)
    assert attrgetter(path)(system.channels[0]) == pytest.approx(exp, abs=0, rel=1e-12)

@pytest.mark.parametrize("path, exp", [
    ("tx.frontend.scheme", "direct"),
    ("tx.frontend.bias_ratio", 1.2),
    ("tx.frontend.modulation_ratio", 1.8),
    ("tx.frontend.laser.cavity_length", 300e-6),
    ("tx.frontend.laser.mirror_loss", 2410.0),
    ("tx.frontend.laser.transparency_density", 1.25e24),
    ("tx.frontend.laser.linewidth_enhancement", 3.0),
])
def test_imdd_direct_modulation(path, exp):
    system, _ = load(DATA / "imdd_direta.yaml")
    assert isinstance(system.channels[0].tx.frontend, DirectModulation)
    assert attrgetter(path)(system.channels[0]) == pytest.approx(exp, abs=0, rel=1e-12)

@pytest.mark.parametrize("file, message", [
    ("erro_chave_desconhecida.yaml", "rolof"),
    ("erro_frequencia_incoerente.yaml", "nao sao coerentes"),
    ("erro_potencia_duplicada.yaml", "nao os dois"),
])
def test_error_files(file, message):
    with pytest.raises(ConfigError, match=message):
        load(DATA / file)

@pytest.mark.parametrize("path, value, message", [
    (("system", "channels", 0, "kind"), "wdm", "kind desconhecido"),
    (("system", "mux"), {"insertion_los_db": 3.0}, r"\['insertion_los_db'\]"),
    (("system", "link", "booster"), {"gain": 10.0}, r"\['gain'\]"),
    (("system", "link", "spans", 0, "amplifer"), {"gain_db": 10.0}, r"\['amplifer'\]"),
    (("system", "link", "spans", 0, "fiber", "birefringence"), {"pmd": 0.1}, r"\['pmd'\]"),
    (("system", "link", "spans", 0, "amplifier"), {"gain_db": 10.0, "nf": 5.0}, r"\['nf'\]"),
])
def test_system_refuses_invalid(tmp_path, path, value, message):
    with pytest.raises(ConfigError, match=message):
        _write(tmp_path, _with(MINIMAL, path, value))

@pytest.mark.parametrize("channel, message", [
    ({"launch_power": 1e-3, "launch_power_dbm": 0.0}, "nao os dois"),
    ({"tx": {"laser": {"power": 1e-3, "power_dbm": 0.0}}}, "nao os dois"),
    ({"rx": {"lo": {"power": 1e-3, "power_dbm": 0.0}}}, "nao os dois"),
    ({"rx": {"lo_source": "ideal"}}, "lo_source"),
    ({"rx": {"dsp": {"taps": 7}}}, r"\['taps'\]"),
    ({"rx": {"dsp": {"mode": "adaptive"}}}, "mode"),
    ({"tx": {"drive_depth": 1.5}}, "drive_depth"),
    ({"tx": {"mzm": {"vpi": 5.0, "vbias": 5.0}}}, "'vbias' e 'vpi' não se aplicam ao coerente"),
    ({"tx": {"mzm": {"vbias": 2.5}}}, "'vbias' não se aplica ao coerente"),
    ({"tx": {"mzm": {"vpi": 5.0, "insertion_loss_db": 0.0}}}, "'vpi' não se aplica ao coerente"),
    ({"tx": {"mzm": {"loss_db": 6.0}}}, r"canal 0: tx.mzm: chave\(s\) desconhecida\(s\) \['loss_db'\]"),
    ({"tx": {"rolof": 0.3}}, r"canal 0: tx: chave\(s\) desconhecida\(s\) \['rolof'\]"),
    ({"tx": {"rolloff": 0.2, "pulse_shape": "rrc"}}, r"canal 0: tx: .*\['pulse_shape'\]"),
    ({"rx": {"lo_power": 1e-3}}, r"canal 0: rx: chave\(s\) desconhecida\(s\) \['lo_power'\]"),
    ({"rx": {"optical_filter": {"bandwidth": 30e9}}}, r"canal 0: rx: .*\['optical_filter'\]"),
])
def test_coherent_refuses_invalid(tmp_path, channel, message):
    base = {"index": 0, "kind": "dcs", "modulation": "16QAM", "pol": "SP", "symbol_rate": 59.84e9,
            "seed": 0}
    cfg = _with(MINIMAL, ("system", "channels"), [base | channel])
    with pytest.raises(ConfigError, match=message):
        _write(tmp_path, cfg)

LASER = yaml.safe_load((DATA / "imdd_direta.yaml").read_text(encoding="utf-8"))[
    "system"]["channels"][0]["tx"]["frontend"]["laser"]

@pytest.mark.parametrize("channel, message", [
    ({"pol": "DP"}, "'pol' nao se aplica"),
    ({"tx": {"rolof": 0.3}}, r"\['rolof'\]"),
    ({"tx": {"frontend": {"scheme": "hybrid"}}}, "scheme"),
    ({"tx": {"frontend": {"scheme": "external", "bias_ratio": 1.2}}}, r"\['bias_ratio'\]"),
    ({"tx": {"frontend": {"scheme": "direct", "bias_ratio": 1.2, "modulation_ratio": 1.8}}},
     "falta 'laser'"),
    ({"tx": {"frontend": {"scheme": "direct", "laser": LASER, "modulation_ratio": 1.8}}},
     "falta 'bias_ratio'"),
    ({"tx": {"frontend": {"scheme": "direct", "laser": {"cavity_length": 300e-6},
                          "bias_ratio": 1.2, "modulation_ratio": 1.8}}}, "tx.frontend.laser"),
    ({"rx": {"optical_filter": {"bandwidth": 30e9, "filter_type": "rectangular", "order": 3}}},
     r"\['order'\]"),
    ({"rx": {"photodetector": {}}}, r"\['photodetector'\]"),
    ({"tx": {"driver": {"filter_type": "butterworth", "filter_order": 5,
                        "bandwidth_factor": 0.8}}}, "'bessel'"),
    ({"rx": {"photodiode": {"filter_type": "butterworth"}}}, "'bessel'"),
])
def test_imdd_refuses_invalid(tmp_path, channel, message):
    base = {"index": 0, "kind": "imdd", "modulation": "OOK", "symbol_rate": 10e9, "seed": 0}
    cfg = _with(MINIMAL, ("system", "channels"), [base | channel])
    with pytest.raises(ConfigError, match=message):
        _write(tmp_path, cfg)

@pytest.mark.parametrize("index, linewidth, power, rolloff", [
    (0, 500e3, 1e-3, 0.18),
    (1, 100e3, 2e-3, 0.18),
])
def test_yaml_anchors_and_local_override(tmp_path, index, linewidth, power, rolloff):
    p = tmp_path / "c.yaml"
    p.write_text(ANCHORS, encoding="utf-8")
    tx = load(p)[0].channels[index].tx
    assert (tx.laser.linewidth, tx.laser.power, tx.rolloff) == (linewidth, power, rolloff)

def _channels_yaml(tmp_path, rates, sps=16, n_symbols=1024):
    raw = yaml.safe_load((DATA / "coerente_minimo.yaml").read_text(encoding="utf-8"))
    raw["system"]["channels"] = [
        {"index": i, "kind": "dcs", "modulation": "16QAM", "pol": "SP", "symbol_rate": r, "seed": i}
        for i, r in enumerate(rates)]
    raw["system"]["channel_spacing"] = 1e12
    raw["simulation"] = {"samples_per_symbol": sps, "n_symbols": n_symbols}
    path = tmp_path / "canais.yaml"
    path.write_text(yaml.safe_dump(raw), encoding="utf-8")
    return path

@pytest.mark.parametrize("rates", [(10e9, 40e9), (40e9, 10e9), (10e9, 20e9, 40e9), (32e9,)])
@pytest.mark.parametrize("sps, n_symbols", [(16, 1024), (4, 2048)])
def test_sampling_rate_comes_from_fastest_channel(tmp_path, rates, sps, n_symbols):
    _, simulation = load(_channels_yaml(tmp_path, rates, sps, n_symbols))
    assert simulation.sampling_rate == pytest.approx(max(rates) * sps, abs=0, rel=1e-12)
    assert simulation.simulation_window == pytest.approx(n_symbols / min(rates), abs=0,
                                                         rel=1e-12)

@pytest.mark.parametrize("rates", [(10e9, 40e9), (10e9, 20e9, 40e9)])
def test_channel_order_does_not_change_the_simulation(tmp_path, rates):
    _, forward = load(_channels_yaml(tmp_path, rates))
    _, backward = load(_channels_yaml(tmp_path, rates[::-1]))
    assert forward == backward

@pytest.mark.parametrize("channel, expected", [
    ({"kind": "imdd", "modulation": "OOK"}, IMDDChannel(0, 10e9, 3)),
    ({"kind": "imdd", "modulation": "PAM4"}, IMDDChannel(0, 10e9, 3, modulation=PAM4)),
    ({"kind": "dcs", "modulation": "16QAM", "rx": {"dsp": {}}},
     CoherentChannel(0, 10e9, 3, rx=CoherentReceiver(dsp=DSPConfig()))),
    ({"kind": "dcs", "modulation": "QPSK", "pol": "SP"},
     CoherentChannel(0, 10e9, 3, modulation=QPSK, pol=Pol.SP)),
])
@pytest.mark.parametrize("n_spans", [1, 3])
@pytest.mark.parametrize("n_symbols", [256, 1024])
def test_minimal_file_matches_the_class_defaults(tmp_path, channel, expected, n_spans, n_symbols):
    cfg = {"system": {"channels": [{"index": 0, "symbol_rate": 10e9, "seed": 3} | channel],
                      "link": {"spans": [{"fiber": {"length": 40e3}} for _ in range(n_spans)]}},
           "simulation": {"samples_per_symbol": 8, "n_symbols": n_symbols}}
    system, simulation = _write(tmp_path, cfg)
    spans = tuple(SpanConfig(FiberConfig(length=40e3)) for _ in range(n_spans))
    assert system == SystemConfig(channels=(expected,), link=LinkConfig(spans=spans))
    assert simulation == SimulationConfig.from_channels([10e9], 8, n_symbols)

@pytest.mark.parametrize("coefficient", [0.0, 0.04, 0.1, 0.5])
@pytest.mark.parametrize("correlation_length", [10.0, 50.0])
def test_pmd_coefficient_is_read_in_ps_per_sqrt_km(tmp_path, coefficient, correlation_length):
    cfg = _with(MINIMAL, ("system", "link", "spans"),
                [{"fiber": {"length": 80e3, "birefringence": {
                    "pmd_coefficient_ps_sqrt_km": coefficient,
                    "correlation_length": correlation_length}}}])
    b = _write(tmp_path, cfg)[0].link.spans[0].fiber.birefringence
    assert b.pmd_coefficient == pytest.approx(coefficient * 1e-12 / 1e3 ** 0.5, abs=0, rel=1e-12)
    assert b.correlation_length == correlation_length
