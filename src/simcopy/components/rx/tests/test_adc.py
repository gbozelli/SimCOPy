import numpy as np
import pytest

from simcopy.components.rx.adc import ADC, BlindReceiver
from simcopy.config.components import ADCConfig, DSPConfig
from simcopy.core.context import SimContext
from simcopy.core.signal import Domain, Signal, SignalError, SignalGeometry, TimeGrid
from simcopy.kernels.common.mapping import map_bits, nearest_points
from simcopy.kernels.rx.adc import resample
from simcopy.kernels.tx.pulse_shaping import raised_cosine_response, shape_pulses

RS = 32e9
N_SYMBOLS = 512


def electrical(sps=8, n_pol=2, seed=0, channel_id=1, domain=Domain.ELECTRICAL):
    rng = np.random.default_rng(seed)
    n = N_SYMBOLS * sps
    s = rng.normal(size=(n_pol, n)) + 1j * rng.normal(size=(n_pol, n))
    g = SignalGeometry(n_symbols=N_SYMBOLS, bits_per_symbol=2, samples_per_symbol=sps, n_pol=n_pol)
    return Signal(samples=s, grid=TimeGrid(sps * RS, n), domain=domain, geometry=g, channel_id=channel_id)


def context(x, seed=1):
    return SimContext(grid=x.grid, root_seed=seed)


@pytest.mark.parametrize("grid_sps", [4, 8, 16])
@pytest.mark.parametrize("adc_sps", [1, 2, 4])
@pytest.mark.parametrize("offset", [0, 1, 3])
def test_without_quantization_takes_every_decimation_th_sample(grid_sps, adc_sps, offset):
    x = electrical(grid_sps)
    y = ADC(ADCConfig(samples_per_symbol=adc_sps, resolution_bits=0), RS, offset)(x, context(x))
    d = grid_sps // adc_sps
    assert np.array_equal(y.samples, x.samples[:, offset % d::d])
    assert y.resolution_bits is None


@pytest.mark.parametrize("bits", [4, 8, 12])
@pytest.mark.parametrize("full_scale", [4.0, 6.0])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_quantization_error_is_at_most_half_a_step(bits, full_scale, n_pol):
    x = electrical(8, n_pol)
    x = x.with_samples(np.clip(x.samples.real, -2.5, 2.5) + 1j * np.clip(x.samples.imag, -2.5, 2.5))
    y = ADC(ADCConfig(2, bits, full_scale), RS)(x, context(x))
    ideal = x.samples[:, ::4]
    for part in (np.real, np.imag):
        rms = np.sqrt(np.mean(part(ideal) ** 2, axis=1, keepdims=True))
        step = 2 * full_scale * rms / 2 ** bits
        assert np.all(np.abs(part(y.samples) - part(ideal)) <= step / 2 * (1 + 1e-12))
    assert y.resolution_bits == bits


@pytest.mark.parametrize("grid_sps", [4, 8])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("channel_id", [None, 2])
def test_output_keeps_identity_at_the_dsp_rate(grid_sps, n_pol, channel_id):
    x = electrical(grid_sps, n_pol, channel_id=channel_id)
    y = ADC(ADCConfig(), RS)(x, context(x))
    assert isinstance(y, Signal)
    assert (y.samples_per_symbol, y.n_pol, y.channel_id, y.symbol_rate) == (2, n_pol, channel_id, RS)
    assert y.geometry.n_symbols == x.geometry.n_symbols


@pytest.mark.parametrize("grid_sps,adc_sps", [(8, 3), (6, 4), (4, 8), (15, 2)])
@pytest.mark.parametrize("offset", [0, 5])
def test_fractional_rate_is_resampled(grid_sps, adc_sps, offset):
    x = electrical(grid_sps)
    y = ADC(ADCConfig(adc_sps, 0), RS, offset)(x, context(x))
    expected = resample(np.roll(x.samples, -offset, axis=1), N_SYMBOLS * adc_sps)
    assert y.samples == pytest.approx(expected, abs=0)
    assert y.grid == TimeGrid(adc_sps * RS, N_SYMBOLS * adc_sps)


@pytest.mark.parametrize("bits", [0, 12])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_adc_refuses_optical_input(bits, n_pol):
    x = electrical(8, n_pol, domain=Domain.OPTICAL)
    with pytest.raises(SignalError, match="electrical"):
        ADC(ADCConfig(2, bits), RS)(x, context(x))


def received(modulation, n_pol, seed, offset, n=4096):
    k = {"QPSK": 2, "16QAM": 4}[modulation]
    rng = np.random.default_rng(seed)
    symbols = np.array([map_bits(rng.integers(0, 2, n * k), modulation) for _ in range(n_pol)])
    h = raised_cosine_response(np.fft.fftfreq(2 * n, 1 / (2 * RS)), RS, 0.2)
    s = np.array([shape_pulses(a, 2, h) for a in symbols])
    s = s * np.exp(1j * (0.7 + 2 * np.pi * offset * np.arange(2 * n) / 2))
    if n_pol == 2:
        c, sn = np.cos(0.4), np.sin(0.4)
        s = np.array([[c, -sn], [sn, c]]) @ s
    g = SignalGeometry(n_symbols=n, bits_per_symbol=k, samples_per_symbol=2, n_pol=n_pol)
    return Signal.at_rate(samples=s, symbol_rate=RS, geometry=g, channel_id=3)


def digital_context(x, seed=1):
    return SimContext(grid=TimeGrid(x.sampling_rate, x.samples.shape[1]), root_seed=seed)


@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("offset", [0.0, 0.002])
@pytest.mark.parametrize("seed", [0, 1])
def test_blind_receiver_lands_on_the_constellation(modulation, n_pol, offset, seed):
    x = received(modulation, n_pol, seed, offset)
    y = BlindReceiver(modulation, DSPConfig())(x, digital_context(x)).samples[:, 200:-200]
    assert np.sqrt(np.mean(np.abs(y - nearest_points(y, modulation)) ** 2)) < 0.02


@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
@pytest.mark.parametrize("offset", [0.001, 0.002, -0.003])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_blind_receiver_estimates_the_frequency_offset(modulation, offset, n_pol):
    x = received(modulation, n_pol, 0, offset)
    assert BlindReceiver(modulation, DSPConfig()).frequency_offset(x) == pytest.approx(offset * RS, rel=0.01)


@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_blind_receiver_output_is_one_sample_per_symbol(modulation, n_pol):
    x = received(modulation, n_pol, 0, 0.0, n=1024)
    y = BlindReceiver(modulation, DSPConfig())(x, digital_context(x))
    assert (y.samples.shape, y.samples_per_symbol, y.channel_id, y.symbol_rate) == \
        ((n_pol, 1024), 1, 3, RS)


@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
@pytest.mark.parametrize("offset", [0.0, 0.002])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_symbols_and_offset_match_the_separate_calls(modulation, offset, n_pol):
    x = received(modulation, n_pol, 0, offset, n=2048)
    receiver = BlindReceiver(modulation, DSPConfig())
    symbols, estimated = receiver.symbols_and_offset(x)
    alone = receiver(x, digital_context(x))
    assert symbols.samples == pytest.approx(alone.samples, abs=0)
    assert (symbols.geometry, symbols.symbol_rate) == (alone.geometry, alone.symbol_rate)
    assert estimated == pytest.approx(receiver.frequency_offset(x), abs=0)


@pytest.mark.parametrize("sps", [1, 4])
@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
def test_blind_receiver_needs_two_samples_per_symbol(sps, modulation):
    s = np.ones((1, 256 * sps), dtype=complex)
    x = Signal.at_rate(samples=s, symbol_rate=RS,
                       geometry=SignalGeometry(n_symbols=256, bits_per_symbol=2, samples_per_symbol=sps, n_pol=1))
    with pytest.raises(SignalError, match="2 amostras por simbolo"):
        BlindReceiver(modulation, DSPConfig())(x, digital_context(x))
    with pytest.raises(SignalError, match="2 amostras por simbolo"):
        BlindReceiver(modulation, DSPConfig()).frequency_offset(x)
