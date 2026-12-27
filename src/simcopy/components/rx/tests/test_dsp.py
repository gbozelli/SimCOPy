import numpy as np
import pytest

from simcopy.components.rx.dsp import DispersionCompensator, FrequencyOffsetCompensator, MatchedFilter
from simcopy.core.context import SimContext
from simcopy.core.device import gpu_available
from simcopy.core.signal import Domain, Signal, SignalError, SignalGeometry, TimeGrid
from simcopy.kernels.common.mapping import map_bits
from simcopy.kernels.tx.pulse_shaping import root_raised_cosine_response, shape_pulses

RS = 32e9
SPS = 8
N_SYMBOLS = 1024
N = N_SYMBOLS * SPS
GRID = TimeGrid(SPS * RS, N)
CTX = SimContext(grid=GRID, root_seed=1)


def waveform(samples, domain=Domain.ELECTRICAL):
    samples = np.atleast_2d(samples)
    g = SignalGeometry(n_symbols=N_SYMBOLS, bits_per_symbol=2, samples_per_symbol=SPS, n_pol=samples.shape[0])
    return Signal(samples=samples, grid=GRID, domain=domain, geometry=g, channel_id=0)


def symbols(modulation, n_pol, seed):
    k = {"QPSK": 2, "16QAM": 4}[modulation]
    rng = np.random.default_rng(seed)
    return np.array([map_bits(rng.integers(0, 2, N_SYMBOLS * k), modulation) for _ in range(n_pol)])


def noise(n_pol, seed):
    rng = np.random.default_rng(seed)
    return waveform(rng.normal(size=(n_pol, N)) + 1j * rng.normal(size=(n_pol, N)))


@pytest.mark.parametrize("beta2_length", [-2e-24, 1.7e-23])
@pytest.mark.parametrize("beta3_length", [0.0, 1e-37])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_dispersion_compensation_is_all_pass_and_invertible(beta2_length, beta3_length, n_pol):
    x = noise(n_pol, 0)
    y = DispersionCompensator(beta2_length, beta3_length=beta3_length)(x, CTX)
    back = DispersionCompensator(-beta2_length, beta3_length=-beta3_length)(y, CTX)
    assert y.power == pytest.approx(x.power, rel=1e-12)
    assert back.samples == pytest.approx(x.samples, abs=1e-12)
    assert not np.allclose(y.samples, x.samples)


@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("seed", [0, 1])
def test_zero_dispersion_is_identity(n_pol, seed):
    x = noise(n_pol, seed)
    y = DispersionCompensator(0.0, frequency_shift=75e9)(x, CTX)
    assert y.samples == pytest.approx(x.samples, abs=1e-12)


@pytest.mark.parametrize("shift_bins", [-300, 50, 1200])
@pytest.mark.parametrize("beta2_length", [-2e-24, 1.7e-23])
def test_frequency_shift_follows_a_shifted_channel(shift_bins, beta2_length):
    shift = shift_bins * GRID.sampling_rate / N
    x = waveform(shape_pulses_all(symbols("QPSK", 1, 0), 0.2))
    carrier = np.exp(2j * np.pi * shift * GRID.time)
    shifted = DispersionCompensator(beta2_length, shift)(x.with_samples(x.samples * carrier), CTX)
    centered = DispersionCompensator(beta2_length)(x, CTX)
    assert shifted.samples == pytest.approx(centered.samples * carrier, abs=1e-10)


@pytest.mark.parametrize("offset_bins", [-40, 0, 13.5, 60])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("seed", [0, 1])
def test_frequency_offset_is_found_and_removed(offset_bins, n_pol, seed):
    offset = offset_bins * GRID.sampling_rate / N
    clean = shape_pulses_all(symbols("QPSK", n_pol, seed), 0.2)
    x = waveform(clean * np.exp(2j * np.pi * offset * GRID.time + 0.3j))
    fo = FrequencyOffsetCompensator(RS)
    y = fo(x, CTX)
    assert fo.offset(x) == pytest.approx(offset, abs=5e-5 * RS)
    assert fo.offset(y) == pytest.approx(0.0, abs=5e-5 * RS)
    assert y.power == pytest.approx(x.power, rel=1e-12)


@pytest.mark.parametrize("rolloff", [0.05, 0.2, 1.0])
@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_matched_filter_after_root_pulse_hits_the_symbols(rolloff, modulation, n_pol):
    a = symbols(modulation, n_pol, 0)
    y = MatchedFilter(RS, rolloff)(waveform(shape_pulses_all(a, rolloff)), CTX)
    assert y.samples[:, ::SPS] == pytest.approx(a, abs=1e-9)


def shape_pulses_all(a, rolloff):
    h = root_raised_cosine_response(GRID.freq, RS, rolloff)
    return np.array([shape_pulses(row, SPS, h) for row in a])


@pytest.mark.parametrize("block", [DispersionCompensator(1e-23), FrequencyOffsetCompensator(RS),
                                   MatchedFilter(RS, 0.2)])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_dsp_blocks_refuse_optical_input(block, n_pol):
    with pytest.raises(SignalError, match="electrical"):
        block(waveform(noise(n_pol, 0).samples, Domain.OPTICAL), CTX)


@pytest.mark.parametrize("block", [DispersionCompensator(1e-23), FrequencyOffsetCompensator(RS),
                                   MatchedFilter(RS, 0.2)])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_dsp_blocks_keep_identity(block, n_pol):
    x = noise(n_pol, 0)
    y = block(x, CTX)
    assert (y.domain, y.n_pol, y.channel_id, y.geometry, y.grid) == \
        (x.domain, x.n_pol, x.channel_id, x.geometry, x.grid)



@pytest.mark.skipif(not gpu_available(), reason="sem GPU CUDA ou sem CuPy")
@pytest.mark.parametrize("block", [DispersionCompensator(1.7e-23, beta3_length=1e-37),
                                   DispersionCompensator(-2e-24, frequency_shift=5e9),
                                   MatchedFilter(RS, 0.1), MatchedFilter(RS, 0.5)])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("seed", [0, 1])
def test_block_on_the_gpu_matches_the_cpu(block, n_pol, seed):
    x = noise(n_pol, seed)
    cpu = block(x, CTX).samples
    gpu = block(x, SimContext(grid=GRID, root_seed=1, device="gpu")).samples
    assert isinstance(gpu, np.ndarray)
    assert gpu == pytest.approx(cpu, abs=1e-13 * float(np.max(np.abs(cpu))))
