import numpy as np
import pytest

from simcopy.components.tx.mapper import Mapper
from simcopy.core.signals import Bits, SignalError, SignalGeometry
from simcopy.kernels.common.mapping import map_bits, pam_drive_levels

RS = 32e9
BITS = {"OOK": 1, "PAM4": 2, "BPSK": 1, "QPSK": 2, "16QAM": 4, "64QAM": 6}


def bits(k, n_symbols=64, n_pol=1, seed=0):
    data = np.random.default_rng(seed).integers(0, 2, (n_pol, n_symbols * k), dtype=np.uint8)
    g = SignalGeometry(n_symbols=n_symbols, bits_per_symbol=k, samples_per_symbol=8, n_pol=n_pol)
    return Bits(data=data, geometry=g)


@pytest.mark.parametrize("modulation", ["BPSK", "QPSK", "16QAM", "64QAM"])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("seed", [0, 3])
def test_coherent_symbols_are_the_constellation_points(modulation, n_pol, seed):
    b = bits(BITS[modulation], n_pol=n_pol, seed=seed)
    y = Mapper(modulation, RS)(b, None)
    for p in range(n_pol):
        assert y.samples[p] == pytest.approx(map_bits(b.data[p], modulation), abs=0)


@pytest.mark.parametrize("modulation", ["OOK", "PAM4"])
@pytest.mark.parametrize("seed", [0, 3])
def test_imdd_symbols_are_levels_between_zero_and_one(modulation, seed):
    b = bits(BITS[modulation], seed=seed)
    y = Mapper(modulation, RS)(b, None)
    assert y.samples[0] == pytest.approx(pam_drive_levels(b.data[0], BITS[modulation]), abs=0)
    assert np.all((y.samples.real >= 0) & (y.samples.real <= 1) & (y.samples.imag == 0))


@pytest.mark.parametrize("modulation", ["OOK", "PAM4", "QPSK", "16QAM"])
@pytest.mark.parametrize("channel_id", [None, 2])
@pytest.mark.parametrize("n_symbols", [16, 64])
def test_output_has_one_sample_per_symbol(modulation, channel_id, n_symbols):
    b = bits(BITS[modulation], n_symbols)
    y = Mapper(modulation, RS, channel_id)(b, None)
    assert (y.samples.shape, y.samples_per_symbol, y.symbol_rate, y.channel_id) == \
        ((1, n_symbols), 1, RS, channel_id)
    assert (y.geometry.n_symbols, y.geometry.bits_per_symbol) == (n_symbols, BITS[modulation])


@pytest.mark.parametrize("modulation", ["8PSK", "32QAM", "PAM8"])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_unknown_modulation_is_refused(modulation, n_pol):
    with pytest.raises(SignalError, match="mapeamento"):
        Mapper(modulation, RS)(bits(2, n_pol=n_pol), None)


@pytest.mark.parametrize("modulation, k", [("QPSK", 4), ("16QAM", 2), ("BPSK", 2), ("OOK", 2),
                                           ("PAM4", 1)])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_bits_per_symbol_must_match_the_modulation(modulation, k, n_pol):
    with pytest.raises(SignalError, match="bit"):
        Mapper(modulation, RS)(bits(k, n_pol=n_pol), None)
