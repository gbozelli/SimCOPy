import numpy as np
import pytest

from simcopy.components.rx.data_aided import DataAidedReceiver
from simcopy.components.tx.mapper import Mapper
from simcopy.config.components import DSPConfig
from simcopy.core.grid import TimeGrid
from simcopy.core.signals import Bits, Domain, SignalError, SignalGeometry, Waveform
from simcopy.kernels.common.mapping import BITS_PER_SYMBOL
from simcopy.kernels.measurement.data_aided import data_aided_receiver

RS = 32e9
N_SYM = 2048


def setup(modulation, n_pol, sps, seed=0):
    k = BITS_PER_SYMBOL[modulation]
    data = np.random.default_rng(seed).integers(0, 2, (n_pol, N_SYM * k), dtype=np.uint8)
    g = SignalGeometry(n_symbols=N_SYM, bits_per_symbol=k, samples_per_symbol=sps, n_pol=n_pol)
    sent = Mapper(modulation, RS, channel_id=1)(Bits(data=data, geometry=g), None)
    rng = np.random.default_rng(seed + 1)
    rows = np.repeat(sent.samples, sps, axis=1) * np.exp(0.4j)
    rows = rows + 0.02 * (rng.standard_normal(rows.shape) + 1j * rng.standard_normal(rows.shape))
    signal = Waveform(samples=rows, grid=TimeGrid(RS * sps, N_SYM * sps), domain=Domain.ELECTRICAL,
                      geometry=g, channel_id=1)
    return signal, sent


@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("guard", [16, 64])
def test_output_is_the_kernel_with_the_dsp_configuration(modulation, n_pol, guard):
    signal, sent = setup(modulation, n_pol, 2)
    dsp = DSPConfig(equalizer_taps=5, phase_window=31, block_length=32)
    y = DataAidedReceiver(2, guard, dsp)([signal, sent], None)
    expected, _ = data_aided_receiver(signal.samples, sent.samples, 2, guard, taps=5,
                                      phase_window=31, block_length=32)
    assert y.samples == pytest.approx(expected, abs=0)
    assert (y.samples_per_symbol, y.geometry.n_symbols, y.channel_id) == \
        (1, N_SYM - 2 * guard, 1)


@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
@pytest.mark.parametrize("sps", [2, 4])
def test_symbols_land_on_the_transmitted(modulation, sps):
    signal, sent = setup(modulation, 1, sps)
    y = DataAidedReceiver(sps, 32, DSPConfig())([signal, sent], None)
    assert np.sqrt(np.mean(np.abs(y.samples - sent.samples[:, 32:-32]) ** 2)) < 0.05


@pytest.mark.parametrize("inputs", [1, 3])
@pytest.mark.parametrize("guard", [0, 16])
def test_needs_signal_and_transmitted_symbols(inputs, guard):
    signal, sent = setup("QPSK", 1, 2)
    with pytest.raises(SignalError, match="duas entradas"):
        DataAidedReceiver(2, guard, DSPConfig())([signal, sent, sent][:inputs], None)


@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("guard", [0, 16])
def test_second_input_must_be_the_mapper_symbols(n_pol, guard):
    signal, _ = setup("QPSK", n_pol, 2)
    with pytest.raises(SignalError, match="tx.mapper"):
        DataAidedReceiver(2, guard, DSPConfig())([signal, signal], None)
