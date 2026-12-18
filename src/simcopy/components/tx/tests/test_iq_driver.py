import numpy as np
import pytest

from simcopy.components.tx.iq_driver import NyquistDriver
from simcopy.core.context import SimContext
from simcopy.core.grid import TimeGrid
from simcopy.core.signals import Bits, Domain, SignalError, SignalGeometry
from simcopy.kernels.common.mapping import BITS_PER_SYMBOL, map_bits
from simcopy.kernels.tx.pulse_shaping import root_raised_cosine_response

RS = 32e9


def bits(modulation, n_symbols=128, sps=8, n_pol=1, seed=0):
    k = BITS_PER_SYMBOL[modulation]
    data = np.random.default_rng(seed).integers(0, 2, (n_pol, n_symbols * k), dtype=np.uint8)
    g = SignalGeometry(n_symbols=n_symbols, bits_per_symbol=k, samples_per_symbol=sps, n_pol=n_pol)
    return Bits(data=data, geometry=g)


def context(n, sps=8):
    return SimContext(grid=TimeGrid(RS * sps, n), root_seed=1)


@pytest.mark.parametrize("modulation", ["BPSK", "QPSK", "16QAM", "64QAM"])
@pytest.mark.parametrize("rolloff", [0.05, 0.2, 1.0])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_raised_cosine_hits_the_symbols_at_their_centers(modulation, rolloff, n_pol):
    b = bits(modulation, n_pol=n_pol)
    y = NyquistDriver(RS, modulation, rolloff, pulse="raised_cosine")(b, context(128 * 8))
    for p in range(n_pol):
        expected = map_bits(b.data[p], modulation)
        assert y.samples[p, ::8] == pytest.approx(expected, abs=1e-12)


@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
@pytest.mark.parametrize("sps", [4, 8])
def test_zero_rolloff_hits_the_symbols_at_their_centers(modulation, sps):
    b = bits(modulation, sps=sps)
    y = NyquistDriver(RS, modulation, 0.0, pulse="raised_cosine")(b, context(128 * sps, sps))
    assert y.samples[0, ::sps] == pytest.approx(map_bits(b.data[0], modulation), abs=1e-12)


@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
@pytest.mark.parametrize("rolloff", [0.1, 0.5])
@pytest.mark.parametrize("sps", [4, 8])
def test_root_raised_cosine_needs_the_matched_filter(modulation, rolloff, sps):
    b = bits(modulation, sps=sps)
    ctx = context(128 * sps, sps)
    y = NyquistDriver(RS, modulation, rolloff, pulse="root_raised_cosine")(b, ctx).samples[0]
    expected = map_bits(b.data[0], modulation)
    h = root_raised_cosine_response(ctx.grid.freq, RS, rolloff)
    matched = np.fft.ifft(np.fft.fft(y) * h)
    assert matched[::sps] == pytest.approx(expected, abs=1e-12)
    assert not np.allclose(y[::sps], expected, atol=1e-3)


@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
@pytest.mark.parametrize("channel_id", [None, 2])
def test_output_is_electrical_with_one_line_per_polarization(modulation, channel_id):
    b = bits(modulation, n_pol=2)
    y = NyquistDriver(RS, modulation, 0.2, channel_id=channel_id, pulse="raised_cosine")(b, context(128 * 8))
    assert (y.domain, y.n_pol, y.channel_id, y.geometry) == (Domain.ELECTRICAL, 2, channel_id,
                                                              b.geometry)


@pytest.mark.parametrize("modulation, match", [("8PSK", "mapeamento"), ("32QAM", "mapeamento")])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_unknown_modulation_is_refused(modulation, match, n_pol):
    b = bits("QPSK", n_pol=n_pol)
    with pytest.raises(SignalError, match=match):
        NyquistDriver(RS, modulation, 0.2, pulse="raised_cosine")(b, context(128 * 8))


@pytest.mark.parametrize("pulse", ["rectangular", "gaussian"])
@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
def test_unknown_pulse_is_refused(pulse, modulation):
    with pytest.raises(SignalError, match="pulso"):
        NyquistDriver(RS, modulation, 0.2, pulse=pulse)(bits(modulation), context(128 * 8))


@pytest.mark.parametrize("modulation, geometry_of", [("QPSK", "16QAM"), ("16QAM", "QPSK"),
                                                     ("BPSK", "QPSK")])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_bits_per_symbol_must_match_the_modulation(modulation, geometry_of, n_pol):
    with pytest.raises(SignalError, match="bit"):
        NyquistDriver(RS, modulation, 0.2, pulse="raised_cosine")(bits(geometry_of, n_pol=n_pol), context(128 * 8))


@pytest.mark.parametrize("extra", [1, 8, 100])
@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
def test_window_must_hold_whole_symbols(extra, modulation):
    with pytest.raises(SignalError, match="inteiro de simbolos"):
        NyquistDriver(RS, modulation, 0.2, pulse="raised_cosine")(bits(modulation), context(128 * 8 + extra))
