import pytest
from simcopy.config.channel import (IMDDChannel, CoherentChannel, Pol, OOK, PAM4, BPSK, QPSK,
                                    QAM16, QAM64, CoherentTransmitter, CoherentReceiver)
from simcopy.config import channel, components, link, system
from simcopy.config.components import (DSPConfig, OpticalFilterConfig, ADCConfig,
                                       ElectricalFilterConfig, PhotodiodeConfig)
from simcopy.config.link import LinkConfig, SpanConfig, FiberConfig, AmplifierConfig
from simcopy.config.system import SystemConfig, ConfigError
from simcopy.core.units import C_LIGHT, wavelength_to_frequency


def _sys(*channels, center_frequency=193.7e12, channel_spacing=75e9):
    return SystemConfig(channels=channels,
                        link=LinkConfig(spans=(SpanConfig(FiberConfig(125e3)),)),
                        center_frequency=center_frequency, channel_spacing=channel_spacing)

@pytest.mark.parametrize("modulation, symbol_rate, seed", [
    (BPSK, 10e9, 0),
    (QPSK, 32e9, 1),
    (QAM16, 59.84e9, 2),
    (QAM64, 50e9, 3),
])
def test_imdd_refuses_coherent_formats(modulation, symbol_rate, seed):
    with pytest.raises(ConfigError, match="kind = IMDD"):
        IMDDChannel(index=0, symbol_rate=symbol_rate, seed=seed, modulation=modulation)

@pytest.mark.parametrize("modulation, symbol_rate, seed", [
    (OOK, 10e9, 0),
    (PAM4, 25e9, 1),
    (OOK, 59.84e9, 2),
])
def test_coherent_refuses_imdd_formats(modulation, symbol_rate, seed):
    with pytest.raises(ConfigError, match="kind = DCS"):
        CoherentChannel(index=0, symbol_rate=symbol_rate, seed=seed, modulation=modulation)

@pytest.mark.parametrize("modulation, symbol_rate, seed", [
    (OOK, 10e9, 0),
    (PAM4, 25e9, 1),
    (OOK, 50e9, 7),
])
def test_imdd_is_always_sp(modulation, symbol_rate, seed):
    assert IMDDChannel(
        index=0, symbol_rate=symbol_rate, seed=seed, modulation=modulation).pol is Pol.SP

@pytest.mark.parametrize("pols, vectorial", [
    ((Pol.SP,), False),
    ((Pol.SP, Pol.SP), False),
    ((Pol.DP,), True),
    ((Pol.SP, Pol.DP), True),
    ((Pol.DP, Pol.DP, Pol.SP), True),
])
def test_link_is_vectorial_with_one_dp_channel(pols, vectorial):
    channels = tuple(CoherentChannel(index=i, symbol_rate=50e9, seed=i, pol=p,
                                     rx=CoherentReceiver(dsp=DSPConfig()))
                  for i, p in enumerate(pols))
    assert _sys(*channels).link_is_vectorial is vectorial

def test_imdd_only_link_is_scalar():
    channels = (IMDDChannel(index=0, symbol_rate=10e9, seed=0),
             IMDDChannel(index=1, symbol_rate=10e9, seed=1))
    assert _sys(*channels).link_is_vectorial is False

@pytest.mark.parametrize("center_frequency, wavelength", [
    (193.7e12, 1547.7153e-9),
    (193.4e12, 1550.1161e-9),
    (191.0e12, 1569.5940e-9),
    (wavelength_to_frequency(1550e-9), 1550e-9),
])
def test_wavelength_derived_from_frequency(center_frequency, wavelength):
    s = _sys(CoherentChannel(index=0, symbol_rate=50e9, seed=0, pol=Pol.SP),
             center_frequency=center_frequency)
    assert s.center_wavelength * s.center_frequency == pytest.approx(C_LIGHT, rel=1e-12)
    assert s.center_wavelength == pytest.approx(wavelength, abs=0.00005e-9)

@pytest.mark.parametrize("n_channels, channel_spacing, offsets", [
    (1, 75e9, [0.0]),
    (2, 75e9, [-37.5e9, 37.5e9]),
    (3, 50e9, [-50e9, 0.0, 50e9]),
    (4, 75e9, [-112.5e9, -37.5e9, 37.5e9, 112.5e9]),
    (4, 100e9, [-150e9, -50e9, 50e9, 150e9]),
])
def test_wdm_grid_symmetric_and_spaced(n_channels, channel_spacing, offsets):
    channels = tuple(CoherentChannel(index=i, symbol_rate=32e9, seed=i, pol=Pol.SP)
                     for i in range(n_channels))
    s = _sys(*channels, channel_spacing=channel_spacing)
    assert s.channel_offsets() == pytest.approx(offsets, abs=0, rel=1e-12)

@pytest.mark.parametrize("kwargs, message", [
    ({"drive_depth": 0.0}, "drive_depth"),
    ({"drive_depth": -0.5}, "drive_depth"),
    ({"drive_depth": 1.01}, "drive_depth"),
    ({"pulse": "gaussian"}, "pulse"),
])
def test_coherent_transmitter_refuses_invalid(kwargs, message):
    with pytest.raises(ConfigError, match=message):
        CoherentTransmitter(**kwargs)

@pytest.mark.parametrize("drive_depth, pulse", [
    (1.0, "raised_cosine"),
    (0.47, "root_raised_cosine"),
    (1e-3, "raised_cosine"),
])
def test_coherent_transmitter_accepts_valid(drive_depth, pulse):
    tx = CoherentTransmitter(drive_depth=drive_depth, pulse=pulse)
    assert (tx.drive_depth, tx.pulse) == (drive_depth, pulse)

@pytest.mark.parametrize("lo_source", ["tx", "ideal", "", "FREE"])
def test_receiver_refuses_unknown_lo_source(lo_source):
    with pytest.raises(ConfigError, match="lo_source"):
        CoherentReceiver(lo_source=lo_source)

@pytest.mark.parametrize("kwargs, message", [
    ({"mode": "adaptive"}, "mode"),
    ({"equalizer_taps": 0}, "equalizer_taps"),
    ({"equalizer_taps": 8}, "equalizer_taps"),
    ({"phase_window": 0}, "phase_window"),
    ({"block_length": 7}, "block_length"),
    ({"step_size": 0.0}, "step_size"),
    ({"test_angles": 1}, "test_angles"),
    ({"cma_iterations": -1}, "cma_iterations"),
    ({"rde_iterations": -1}, "rde_iterations"),
    ({"dd_iterations": -2}, "dd_iterations"),
])
def test_dsp_refuses_invalid(kwargs, message):
    with pytest.raises(ConfigError, match=message):
        DSPConfig(**kwargs)

@pytest.mark.parametrize("bandwidth, filter_order", [
    (30e9, None),
    (70e9, None),
])
def test_supergaussian_filter_requires_order(bandwidth, filter_order):
    with pytest.raises(ConfigError, match="filter_order"):
        OpticalFilterConfig(bandwidth, "supergaussian", filter_order)

@pytest.mark.parametrize("bandwidth, filter_type, filter_order", [
    (30e9, "supergaussian", 3),
    (70e9, "supergaussian", 1),
    (50e9, "rectangular", None),
])
def test_optical_filter_accepts_valid(bandwidth, filter_type, filter_order):
    f = OpticalFilterConfig(bandwidth, filter_type, filter_order)
    assert (f.bandwidth, f.filter_type, f.filter_order) == (bandwidth, filter_type, filter_order)

@pytest.mark.parametrize("kwargs, match", [
    ({"mode": "fixed_gain"}, "gain_db"),
    ({"mode": "target_output_power"}, "output_power"),
    ({}, "output_power"),
    ({"mode": "fixed_gain", "gain_db": 10.0, "saturation_power": 0.0}, "positiva"),
    ({"mode": "fixed_gain", "gain_db": 10.0, "saturation_power": -1.0}, "positiva"),
    ({"output_power": 1e-3, "saturation_power": 1e-2}, "fixed_gain"),
])
@pytest.mark.parametrize("noise_figure_db", [5.0, 3.0])
def test_amplifier_config_refuses_inconsistent(kwargs, match, noise_figure_db):
    with pytest.raises(ConfigError, match=match):
        AmplifierConfig(noise_figure_db=noise_figure_db, **kwargs)

@pytest.mark.parametrize("kwargs", [
    {"mode": "fixed_gain", "gain_db": 20.0},
    {"mode": "fixed_gain", "gain_db": 0.0, "saturation_power": 1e-2},
    {"output_power": 1e-3},
    {"mode": "target_output_power", "output_power": 0.0},
])
@pytest.mark.parametrize("noise_figure_db", [5.0, 3.0])
def test_amplifier_config_accepts_valid(kwargs, noise_figure_db):
    a = AmplifierConfig(noise_figure_db=noise_figure_db, **kwargs)
    assert {k: getattr(a, k) for k in kwargs} == kwargs

@pytest.mark.parametrize("kwargs, match", [
    ({"pol": Pol.DP}, "pede rx.dsp"),
    ({"pol": Pol.DP, "modulation": QPSK}, "pede rx.dsp"),
    ({"pol": Pol.SP, "modulation": QAM16,
      "tx": CoherentTransmitter(pulse="root_raised_cosine")}, "filtro casado"),
    ({"pol": Pol.SP, "modulation": QAM64,
      "tx": CoherentTransmitter(pulse="root_raised_cosine")}, "filtro casado"),
])
@pytest.mark.parametrize("symbol_rate, seed", [(32e9, 0), (59.84e9, 7)])
def test_coherent_channel_without_dsp_refuses(kwargs, match, symbol_rate, seed):
    with pytest.raises(ConfigError, match=match):
        CoherentChannel(index=0, symbol_rate=symbol_rate, seed=seed,
                        rx=CoherentReceiver(dsp=None), **kwargs)

@pytest.mark.parametrize("kwargs", [
    {"pol": Pol.SP, "modulation": QPSK},
    {"pol": Pol.SP, "modulation": BPSK, "tx": CoherentTransmitter(pulse="root_raised_cosine")},
    {"pol": Pol.SP, "modulation": QPSK, "tx": CoherentTransmitter(pulse="root_raised_cosine")},
    {"pol": Pol.SP, "modulation": QAM16},
    {"pol": Pol.DP, "modulation": QAM16, "rx": CoherentReceiver(dsp=DSPConfig())},
    {"pol": Pol.SP, "modulation": QAM64, "tx": CoherentTransmitter(pulse="root_raised_cosine"),
     "rx": CoherentReceiver(dsp=DSPConfig())},
])
@pytest.mark.parametrize("symbol_rate, seed", [(32e9, 0), (59.84e9, 7)])
def test_coherent_channel_accepts_valid(kwargs, symbol_rate, seed):
    c = CoherentChannel(index=0, symbol_rate=symbol_rate, seed=seed, **kwargs)
    assert c.pol is kwargs["pol"]

@pytest.mark.parametrize("adc_sps", [1, 3, 4, 8])
@pytest.mark.parametrize("lo_source", ["free", "tx_laser"])
def test_blind_receiver_needs_two_samples_per_symbol(adc_sps, lo_source):
    with pytest.raises(ConfigError, match="samples_per_symbol = 2"):
        CoherentReceiver(lo_source=lo_source, adc=ADCConfig(samples_per_symbol=adc_sps),
                         dsp=DSPConfig(mode="blind"))

@pytest.mark.parametrize("mode, adc_sps", [("blind", 2), ("data_aided", 2), ("data_aided", 3),
                                           ("data_aided", 8)])
@pytest.mark.parametrize("lo_source", ["free", "tx_laser"])
def test_receiver_accepts_adc_rate(mode, adc_sps, lo_source):
    rx = CoherentReceiver(lo_source=lo_source, adc=ADCConfig(samples_per_symbol=adc_sps),
                          dsp=DSPConfig(mode=mode))
    assert rx.adc.samples_per_symbol == adc_sps

def _public(module):
    own = lambda v: getattr(v, "__module__", module.__name__) == module.__name__
    return [n for n, v in vars(module).items() if not n.startswith("_") and own(v)]

@pytest.mark.parametrize("module, name", [(m, n) for m in (channel, components, link)
                                          for n in _public(m)])
def test_system_reexports_every_class(module, name):
    assert getattr(system, name) is getattr(module, name)
    assert name in system.__all__

@pytest.mark.parametrize("make", [
    lambda t: ElectricalFilterConfig(filter_order=5, bandwidth_factor=0.8, filter_type=t),
    lambda t: PhotodiodeConfig(filter_type=t),
])
@pytest.mark.parametrize("filter_type", ["butterworth", "Bessel", "chebyshev"])
def test_electrical_filters_are_bessel_only(make, filter_type):
    with pytest.raises(ConfigError, match="'bessel'"):
        make(filter_type)

@pytest.mark.parametrize("make", [
    lambda: ElectricalFilterConfig(filter_order=5, bandwidth_factor=0.8),
    lambda: ElectricalFilterConfig(filter_order=2, bandwidth_factor=0.75, filter_type="bessel"),
    lambda: PhotodiodeConfig(),
    lambda: PhotodiodeConfig(filter_type="bessel", filter_order=2),
])
def test_bessel_filters_are_accepted(make):
    assert make().filter_type == "bessel"
