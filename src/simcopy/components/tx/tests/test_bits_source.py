import numpy as np
import pytest

from simcopy.components.tx.bits_source import BitSource
from simcopy.core.context import SimContext
from simcopy.core.grid import TimeGrid
from simcopy.core.signals import Bits, SignalGeometry


def geometry(n_symbols=4096, bits_per_symbol=2, n_pol=1):
    return SignalGeometry(n_symbols=n_symbols, bits_per_symbol=bits_per_symbol,
                          samples_per_symbol=4, n_pol=n_pol)


def context(root_seed=1, n=16384):
    return SimContext(grid=TimeGrid(64e9, n), root_seed=root_seed)


@pytest.mark.parametrize("bits_per_symbol", [1, 2, 4, 6])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("n_symbols", [64, 4096])
def test_shape_type_and_values(bits_per_symbol, n_pol, n_symbols):
    g = geometry(n_symbols, bits_per_symbol, n_pol)
    b = BitSource(g, seed=3)(None, context())
    assert isinstance(b, Bits)
    assert b.data.shape == (n_pol, n_symbols * bits_per_symbol)
    assert b.data.dtype == np.uint8
    assert set(np.unique(b.data)) <= {0, 1}
    assert b.geometry == g


@pytest.mark.parametrize("seed", [0, 7, 123])
@pytest.mark.parametrize("root_seeds", [(1, 2), (5, 99)])
def test_bits_depend_only_on_the_channel_seed(seed, root_seeds):
    g = geometry()
    a = BitSource(g, seed)(None, context(root_seeds[0])).data
    b = BitSource(g, seed)(None, context(root_seeds[1])).data
    assert np.array_equal(a, b)


@pytest.mark.parametrize("seeds", [(0, 1), (7, 8), (3, 300)])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_different_seeds_give_different_bits(seeds, n_pol):
    g = geometry(n_pol=n_pol)
    a, b = (BitSource(g, s)(None, context()).data for s in seeds)
    assert not np.array_equal(a, b)


@pytest.mark.parametrize("seed", [0, 1, 2])
@pytest.mark.parametrize("bits_per_symbol", [1, 4])
def test_bits_are_balanced(seed, bits_per_symbol):
    b = BitSource(geometry(16384, bits_per_symbol), seed)(None, context()).data
    assert np.mean(b) == pytest.approx(0.5, abs=0.02)


@pytest.mark.parametrize("seed", [0, 5])
@pytest.mark.parametrize("ignored", [None, "anything", 42])
def test_input_is_ignored(seed, ignored):
    g = geometry()
    assert np.array_equal(BitSource(g, seed)(ignored, context()).data,
                          BitSource(g, seed)(None, context()).data)
