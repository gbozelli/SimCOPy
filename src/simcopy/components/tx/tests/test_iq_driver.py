from dataclasses import replace
import numpy as np
import pytest

from simcopy.components.tx.iq_driver import NyquistDriver
from simcopy.components.tx.mapper import Mapper
from simcopy.core.context import SimContext
from simcopy.core.grid import TimeGrid
from simcopy.core.signals import Bits, DigitalSignal, Domain, SignalError, SignalGeometry
from simcopy.kernels.common.mapping import BITS_PER_SYMBOL
from simcopy.kernels.tx.pulse_shaping import root_raised_cosine_response

RS = 32e9


def symbols(modulation, n_symbols=128, n_pol=1, seed=0):
    k = BITS_PER_SYMBOL[modulation]
    data = np.random.default_rng(seed).integers(0, 2, (n_pol, n_symbols * k), dtype=np.uint8)
    g = SignalGeometry(n_symbols=n_symbols, bits_per_symbol=k, samples_per_symbol=1, n_pol=n_pol)
    return Mapper(modulation, RS)(Bits(data=data, geometry=g), None)


def context(n, sps=8):
    return SimContext(grid=TimeGrid(RS * sps, n), root_seed=1)


@pytest.mark.parametrize("modulation", ["BPSK", "QPSK", "16QAM", "64QAM"])
@pytest.mark.parametrize("rolloff", [0.05, 0.2, 1.0])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_raised_cosine_hits_the_symbols_at_their_centers(modulation, rolloff, n_pol):
    s = symbols(modulation, n_pol=n_pol)
    y = NyquistDriver(RS, rolloff, "raised_cosine")(s, context(128 * 8))
    for p in range(n_pol):
        assert y.samples[p, ::8] == pytest.approx(s.samples[p], abs=1e-12)


@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
@pytest.mark.parametrize("sps", [4, 8])
def test_zero_rolloff_hits_the_symbols_at_their_centers(modulation, sps):
    s = symbols(modulation)
    y = NyquistDriver(RS, 0.0, "raised_cosine")(s, context(128 * sps, sps))
    assert y.samples[0, ::sps] == pytest.approx(s.samples[0], abs=1e-12)


@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
@pytest.mark.parametrize("rolloff", [0.1, 0.5])
@pytest.mark.parametrize("sps", [4, 8])
def test_root_raised_cosine_needs_the_matched_filter(modulation, rolloff, sps):
    s = symbols(modulation)
    ctx = context(128 * sps, sps)
    y = NyquistDriver(RS, rolloff, "root_raised_cosine")(s, ctx).samples[0]
    h = root_raised_cosine_response(ctx.grid.freq, RS, rolloff)
    matched = np.fft.ifft(np.fft.fft(y) * h)
    assert matched[::sps] == pytest.approx(s.samples[0], abs=1e-12)
    assert not np.allclose(y[::sps], s.samples[0], atol=1e-3)


@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
@pytest.mark.parametrize("channel_id", [None, 2])
@pytest.mark.parametrize("sps", [4, 8])
def test_output_is_electrical_with_one_line_per_polarization(modulation, channel_id, sps):
    s = symbols(modulation, n_pol=2)
    y = NyquistDriver(RS, 0.2, "raised_cosine", channel_id=channel_id)(s, context(128 * sps, sps))
    assert (y.domain, y.n_pol, y.channel_id, y.geometry) == \
        (Domain.ELECTRICAL, 2, channel_id, replace(s.geometry, samples_per_symbol=sps))


@pytest.mark.parametrize("pulse", ["rectangular", "gaussian"])
@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
def test_unknown_pulse_is_refused(pulse, modulation):
    with pytest.raises(SignalError, match="pulso"):
        NyquistDriver(RS, 0.2, pulse)(symbols(modulation), context(128 * 8))


@pytest.mark.parametrize("sps", [2, 4])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_refuses_samples_instead_of_symbols(sps, n_pol):
    g = SignalGeometry(n_symbols=128, bits_per_symbol=2, samples_per_symbol=sps, n_pol=n_pol)
    x = DigitalSignal(samples=np.zeros((n_pol, 128 * sps), dtype=complex), symbol_rate=RS,
                      geometry=g)
    with pytest.raises(SignalError, match="tx.mapper"):
        NyquistDriver(RS, 0.2, "raised_cosine")(x, context(128 * 8))


@pytest.mark.parametrize("extra", [1, 8, 100])
@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
def test_window_must_hold_whole_symbols(extra, modulation):
    with pytest.raises(SignalError, match="inteiro de simbolos"):
        NyquistDriver(RS, 0.2, "raised_cosine")(symbols(modulation), context(128 * 8 + extra))
