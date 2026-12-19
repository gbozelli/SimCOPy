from dataclasses import FrozenInstanceError
import pytest
from simcopy.config.simulation import SimulationConfig
from simcopy.config.system import ConfigError


@pytest.mark.parametrize("symbol_rate, sps, n_symbols, sampling_rate, window", [
    (59.84e9, 16, 1024, 957.44e9, 1024 / 59.84e9),
    (59.84e9, 16, 2**18, 957.44e9, 2**18 / 59.84e9),
    (32e9, 8, 2048, 256e9, 64e-9),
    (10e9, 16, 1000, 160e9, 100e-9),
    (10e9, 2, 1000, 20e9, 100e-9),
])
def test_from_symbols(symbol_rate, sps, n_symbols, sampling_rate, window):
    sim = SimulationConfig.from_symbols(symbol_rate, sps, n_symbols)
    assert sim.sampling_rate == pytest.approx(sampling_rate, abs=0, rel=1e-12)
    assert sim.simulation_window == pytest.approx(window, abs=0, rel=1e-12)
    assert sim.simulation_window * sim.sampling_rate == pytest.approx(n_symbols * sps, abs=0,
                                                                      rel=1e-12)

@pytest.mark.parametrize("symbol_rate, sps, n_symbols", [
    (59.84e9, 16, 1024),
    (10e9, 8, 2048),
])
def test_defaults(symbol_rate, sps, n_symbols):
    sim = SimulationConfig.from_symbols(symbol_rate, sps, n_symbols)
    assert (sim.root_seed, sim.ssfm_max_step, sim.ssfm_max_phase_change_deg) == (0, 5e3, 0.5)
    assert (sim.force_power_of_two, sim.broadening_margin) == (True, 1.2)
    assert (sim.shot_noise, sim.thermal_noise) == (True, True)

@pytest.mark.parametrize("kwargs", [
    {"root_seed": 7},
    {"ssfm_max_step": 1e3, "ssfm_max_phase_change_deg": 0.2},
    {"force_power_of_two": False, "broadening_margin": 1.5},
    {"shot_noise": False, "thermal_noise": False},
])
def test_from_symbols_passes_other_fields(kwargs):
    sim = SimulationConfig.from_symbols(59.84e9, 16, 1024, **kwargs)
    assert all(getattr(sim, k) == v for k, v in kwargs.items())

@pytest.mark.parametrize("rates", [
    (10e9, 32e9, 59.84e9), (59.84e9, 10e9, 32e9), (32e9,), (32e9, 32e9),
])
@pytest.mark.parametrize("sps, n_symbols", [(16, 1024), (2, 4096)])
def test_from_channels_uses_fastest_for_rate_and_slowest_for_window(rates, sps, n_symbols):
    sim = SimulationConfig.from_channels(rates, sps, n_symbols)
    assert sim.sampling_rate == pytest.approx(max(rates) * sps, abs=0, rel=1e-12)
    assert sim.simulation_window == pytest.approx(n_symbols / min(rates), abs=0, rel=1e-12)

@pytest.mark.parametrize("rate, sps, n_symbols", [(59.84e9, 16, 1024), (10e9, 2, 1000)])
def test_from_symbols_is_from_channels_with_one_rate(rate, sps, n_symbols):
    assert SimulationConfig.from_symbols(rate, sps, n_symbols) ==         SimulationConfig.from_channels([rate], sps, n_symbols)

@pytest.mark.parametrize("field, value", [
    ("sampling_rate", 1e12),
    ("root_seed", 1),
    ("shot_noise", False),
])
def test_is_frozen(field, value):
    sim = SimulationConfig.from_symbols(59.84e9, 16, 1024)
    with pytest.raises(FrozenInstanceError):
        setattr(sim, field, value)

@pytest.mark.parametrize("tolerance", [0.0, -1e-5])
def test_local_error_must_be_positive(tolerance):
    with pytest.raises(ConfigError, match="ssfm_local_error"):
        SimulationConfig.from_symbols(59.84e9, 16, 1024, ssfm_local_error=tolerance)

@pytest.mark.parametrize("tolerance", [None, 1e-5, 1e-3])
def test_local_error_is_optional(tolerance):
    sim = SimulationConfig.from_symbols(59.84e9, 16, 1024, ssfm_local_error=tolerance)
    assert sim.ssfm_local_error == tolerance

@pytest.mark.parametrize("precision", ["float", "complex64", "Single", ""])
@pytest.mark.parametrize("sps", [8, 16])
def test_unknown_precision_is_refused(precision, sps):
    with pytest.raises(ConfigError, match="precision"):
        SimulationConfig.from_symbols(59.84e9, sps, 1024, precision=precision)

@pytest.mark.parametrize("precision", ["double", "single"])
@pytest.mark.parametrize("sps", [8, 16])
def test_precision_is_kept(precision, sps):
    assert SimulationConfig.from_symbols(59.84e9, sps, 1024, precision=precision).precision == \
        precision

@pytest.mark.parametrize("sps", [8, 16])
def test_default_precision_is_double(sps):
    assert SimulationConfig.from_symbols(59.84e9, sps, 1024).precision == "double"

@pytest.mark.parametrize("device", ["cuda", "CPU", "gpu0", ""])
@pytest.mark.parametrize("precision", ["double", "single"])
def test_unknown_device_is_refused(device, precision):
    with pytest.raises(ConfigError, match="device"):
        SimulationConfig.from_symbols(59.84e9, 16, 1024, device=device, precision=precision)

@pytest.mark.parametrize("device", ["cpu", "gpu"])
@pytest.mark.parametrize("precision", ["double", "single"])
def test_device_is_kept_without_touching_the_gpu(device, precision):
    sim = SimulationConfig.from_symbols(59.84e9, 16, 1024, device=device, precision=precision)
    assert (sim.device, sim.precision) == (device, precision)

@pytest.mark.parametrize("sps", [8, 16])
def test_default_device_is_cpu(sps):
    assert SimulationConfig.from_symbols(59.84e9, sps, 1024).device == "cpu"

@pytest.mark.parametrize("fft", ["fftw", "MKL", "scipy", ""])
@pytest.mark.parametrize("device", ["cpu", "gpu"])
def test_unknown_fft_is_refused(fft, device):
    with pytest.raises(ConfigError, match="fft"):
        SimulationConfig.from_symbols(59.84e9, 16, 1024, fft=fft, device=device)

@pytest.mark.parametrize("fft", ["numpy", "mkl"])
@pytest.mark.parametrize("precision", ["double", "single"])
def test_fft_is_kept_without_importing_it(fft, precision):
    sim = SimulationConfig.from_symbols(59.84e9, 16, 1024, fft=fft, precision=precision)
    assert (sim.fft, sim.precision) == (fft, precision)

@pytest.mark.parametrize("sps", [8, 16])
def test_default_fft_is_numpy(sps):
    assert SimulationConfig.from_symbols(59.84e9, sps, 1024).fft == "numpy"

@pytest.mark.parametrize("channels, expected", [
    ([0], (0,)),
    ([3, 1], (3, 1)),
    ((2,), (2,)),
    (range(4), (0, 1, 2, 3)),
])
@pytest.mark.parametrize("sps", [8, 16])
def test_measured_channels_become_a_tuple(channels, expected, sps):
    sim = SimulationConfig.from_symbols(59.84e9, sps, 1024, measured_channels=channels)
    assert sim.measured_channels == expected

@pytest.mark.parametrize("channels", [[], (), [1, 1], [0, 2, 0]])
@pytest.mark.parametrize("sps", [8, 16])
def test_empty_or_repeated_measured_channels_are_refused(channels, sps):
    with pytest.raises(ConfigError, match="measured_channels"):
        SimulationConfig.from_symbols(59.84e9, sps, 1024, measured_channels=channels)

@pytest.mark.parametrize("sps", [8, 16])
def test_default_measures_every_channel(sps):
    assert SimulationConfig.from_symbols(59.84e9, sps, 1024).measured_channels is None

@pytest.mark.parametrize("threads", [0, -1, -8])
@pytest.mark.parametrize("device", ["cpu", "gpu"])
def test_threads_below_one_are_refused(threads, device):
    with pytest.raises(ConfigError, match="threads"):
        SimulationConfig.from_symbols(59.84e9, 16, 1024, threads=threads, device=device)

@pytest.mark.parametrize("threads", [None, 1, 2, 64])
@pytest.mark.parametrize("device", ["cpu", "gpu"])
def test_threads_are_kept(threads, device):
    assert SimulationConfig.from_symbols(59.84e9, 16, 1024, threads=threads,
                                         device=device).threads == threads
