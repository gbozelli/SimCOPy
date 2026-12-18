import numpy as np
import pytest

from simcopy.components.rx.demapper import Demapper
from simcopy.components.tx.mapper import Mapper
from simcopy.core.signals import Bits, DigitalSignal, SignalError, SignalGeometry
from simcopy.kernels.common.mapping import BITS_PER_SYMBOL

RS = 32e9


def bits(modulation, n_symbols=256, n_pol=1, seed=0):
    k = BITS_PER_SYMBOL[modulation]
    data = np.random.default_rng(seed).integers(0, 2, (n_pol, n_symbols * k), dtype=np.uint8)
    g = SignalGeometry(n_symbols=n_symbols, bits_per_symbol=k, samples_per_symbol=8, n_pol=n_pol)
    return Bits(data=data, geometry=g)


@pytest.mark.parametrize("modulation", ["BPSK", "QPSK", "16QAM", "64QAM"])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("seed", [0, 5])
def test_demapper_undoes_the_mapper(modulation, n_pol, seed):
    b = bits(modulation, n_pol=n_pol, seed=seed)
    out = Demapper(modulation)(Mapper(modulation, RS)(b, None), None)
    assert np.array_equal(out.data, b.data)
    assert out.geometry.bits_per_symbol == BITS_PER_SYMBOL[modulation]


@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
@pytest.mark.parametrize("scale", [0.0, 0.05])
def test_small_noise_keeps_the_decisions(modulation, scale):
    b = bits(modulation)
    s = Mapper(modulation, RS)(b, None)
    rng = np.random.default_rng(1)
    noisy = s.samples + scale * (rng.standard_normal(s.samples.shape)
                                 + 1j * rng.standard_normal(s.samples.shape))
    x = DigitalSignal(samples=noisy, symbol_rate=RS, geometry=s.geometry)
    assert np.array_equal(Demapper(modulation)(x, None).data, b.data)


@pytest.mark.parametrize("modulation", ["OOK", "PAM4", "8PSK"])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_only_coherent_formats(modulation, n_pol):
    s = Mapper("QPSK", RS)(bits("QPSK", n_pol=n_pol), None)
    with pytest.raises(SignalError, match="coerente"):
        Demapper(modulation)(s, None)


@pytest.mark.parametrize("sps", [2, 4])
@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
def test_refuses_more_than_one_sample_per_symbol(sps, modulation):
    g = SignalGeometry(n_symbols=16, bits_per_symbol=BITS_PER_SYMBOL[modulation],
                       samples_per_symbol=sps, n_pol=1)
    x = DigitalSignal(samples=np.zeros((1, 16 * sps), dtype=complex), symbol_rate=RS, geometry=g)
    with pytest.raises(SignalError, match="um simbolo por amostra"):
        Demapper(modulation)(x, None)
