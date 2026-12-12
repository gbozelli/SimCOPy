import pytest
from simcopy.config.system import (IMDDChannel, CoherentChannel, SystemConfig, LinkConfig,
                                   SpanConfig, FiberConfig, Pol, OOK, PAM4, BPSK, QPSK, QAM16,
                                   QAM64, CoherentTransmitter, CoherentReceiver, DSPConfig,
                                   OpticalFilterConfig, ConfigError)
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
    channels = tuple(CoherentChannel(index=i, symbol_rate=50e9, seed=i, pol=p)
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
    s = _sys(CoherentChannel(index=0, symbol_rate=50e9, seed=0), center_frequency=center_frequency)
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
    channels = tuple(CoherentChannel(index=i, symbol_rate=32e9, seed=i) for i in range(n_channels))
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
