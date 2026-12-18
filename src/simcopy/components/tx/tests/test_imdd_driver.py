from dataclasses import replace
import numpy as np
import pytest

from simcopy.components.tx.imdd_driver import NRZDriver
from simcopy.components.tx.mapper import Mapper
from simcopy.config.components import ElectricalFilterConfig
from simcopy.core.context import SimContext
from simcopy.core.grid import TimeGrid
from simcopy.core.signals import Bits, DigitalSignal, Domain, SignalError, SignalGeometry

RS = 10e9
FORMAT = {1: "OOK", 2: "PAM4"}


def levels(data, bits_per_symbol, n_pol=1):
    data = np.atleast_2d(np.asarray(data, dtype=np.uint8))
    g = SignalGeometry(n_symbols=data.shape[1] // bits_per_symbol, bits_per_symbol=bits_per_symbol,
                       samples_per_symbol=1, n_pol=n_pol)
    return Mapper(FORMAT[bits_per_symbol], RS)(Bits(data=data, geometry=g), None)


def context(n, sps=8):
    return SimContext(grid=TimeGrid(RS * sps, n), root_seed=1)


def random_bits(n_bits, seed=0):
    return np.random.default_rng(seed).integers(0, 2, n_bits)


@pytest.mark.parametrize("sps", [4, 8, 16])
@pytest.mark.parametrize("seed", [0, 1])
def test_ook_without_filter_is_the_nrz_of_the_bits(sps, seed):
    data = random_bits(64, seed)
    y = NRZDriver(RS)(levels(data, 1), context(64 * sps, sps))
    assert y.samples[0] == pytest.approx(np.repeat(data, sps).astype(complex), abs=0, rel=0)


@pytest.mark.parametrize("pair, level", [((0, 0), 0.0), ((0, 1), 1 / 3), ((1, 1), 2 / 3),
                                         ((1, 0), 1.0)])
@pytest.mark.parametrize("sps", [4, 8])
def test_pam4_levels_follow_gray_code(pair, level, sps):
    y = NRZDriver(RS)(levels(list(pair) * 8, 2), context(8 * sps, sps))
    assert y.samples[0].real == pytest.approx(np.full(8 * sps, level), abs=1e-15)


@pytest.mark.parametrize("bits_per_symbol", [1, 2])
@pytest.mark.parametrize("extra", [1, 13])
def test_last_level_is_held_until_the_end_of_the_window(bits_per_symbol, extra):
    sps = 8
    s = levels(random_bits(32 * bits_per_symbol, 3), bits_per_symbol)
    y = NRZDriver(RS)(s, context(32 * sps + extra, sps)).samples[0].real
    assert y[32 * sps:] == pytest.approx(np.full(extra, y[32 * sps - 1]), abs=0, rel=0)


@pytest.mark.parametrize("kind, order", [("bessel", 4), ("bessel", 2), ("bessel", 5)])
@pytest.mark.parametrize("bits_per_symbol", [1, 2])
def test_filter_keeps_the_mean_and_smooths(kind, order, bits_per_symbol):
    sps = 16
    s = levels(random_bits(256 * bits_per_symbol, 4), bits_per_symbol)
    f = ElectricalFilterConfig(filter_order=order, bandwidth_factor=0.75, filter_type=kind)
    raw = NRZDriver(RS)(s, context(256 * sps, sps)).samples[0].real
    smooth = NRZDriver(RS, f)(s, context(256 * sps, sps)).samples[0].real
    assert np.mean(smooth) == pytest.approx(np.mean(raw), rel=1e-12)
    assert np.max(np.abs(np.diff(smooth))) < np.max(np.abs(np.diff(raw)))


@pytest.mark.parametrize("bits_per_symbol", [1, 2])
@pytest.mark.parametrize("channel_id", [None, 0, 3])
@pytest.mark.parametrize("sps", [4, 8])
def test_output_is_a_single_electrical_line(bits_per_symbol, channel_id, sps):
    s = levels(random_bits(16 * bits_per_symbol), bits_per_symbol)
    y = NRZDriver(RS, channel_id=channel_id)(s, context(16 * sps, sps))
    assert (y.domain, y.n_pol, y.channel_id, y.geometry) == \
        (Domain.ELECTRICAL, 1, channel_id, replace(s.geometry, samples_per_symbol=sps))
    assert np.all(y.samples.imag == 0.0)


@pytest.mark.parametrize("bits_per_symbol", [1, 2])
@pytest.mark.parametrize("channel_id", [None, 1])
def test_refuses_two_polarizations(bits_per_symbol, channel_id):
    s = levels(np.zeros((2, 8 * bits_per_symbol)), bits_per_symbol, n_pol=2)
    with pytest.raises(SignalError, match="uma polarizacao"):
        NRZDriver(RS, channel_id=channel_id)(s, context(64))


@pytest.mark.parametrize("sps", [2, 8])
@pytest.mark.parametrize("bits_per_symbol", [1, 2])
def test_refuses_samples_instead_of_symbols(sps, bits_per_symbol):
    g = SignalGeometry(n_symbols=8, bits_per_symbol=bits_per_symbol, samples_per_symbol=sps,
                       n_pol=1)
    x = DigitalSignal(samples=np.zeros((1, 8 * sps), dtype=complex), symbol_rate=RS, geometry=g)
    with pytest.raises(SignalError, match="tx.mapper"):
        NRZDriver(RS)(x, context(64))
