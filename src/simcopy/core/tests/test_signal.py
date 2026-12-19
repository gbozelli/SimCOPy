import numpy as np
import pytest
from simcopy.core.signal import Bits, Domain, Signal, SignalError, SignalGeometry, TimeGrid
from pytest import approx


def _dig(n_sym, samples_per_symbol, n_pol, symbol_rate, bits_per_symbol, **kw):
    geo = SignalGeometry(n_sym, bits_per_symbol, samples_per_symbol, n_pol)
    return Signal.at_rate(
        np.zeros((n_pol, n_sym * samples_per_symbol), complex), symbol_rate, geo, **kw)

def _wf(samples, sampling_rate, n, domain, n_sym, bits_per_sym, sps):
    return Signal(samples, TimeGrid(sampling_rate, n), domain,
                  SignalGeometry(n_sym, bits_per_sym, sps, samples.shape[0]))

@pytest.mark.parametrize("n_symbols, bits_per_symbol, samples_per_symbol, n_pol, n_bits, n_samples", [
    (1000, 4, 16, 2, 8000, 16000),
    (1000, 4, 16, 1, 4000, 16000),
    (1000, 2, 8, 2, 4000, 8000),
    (1000, 2, 8, 1, 2000, 8000),
])
def test_geometry_samples_bits(n_symbols, bits_per_symbol, samples_per_symbol, n_pol, n_bits, n_samples):
    g = SignalGeometry(n_symbols=n_symbols, bits_per_symbol=bits_per_symbol, samples_per_symbol=samples_per_symbol, n_pol=n_pol)
    assert g.n_bits == n_bits
    assert g.n_samples == n_samples

@pytest.mark.parametrize("n_symbols, bits_per_symbol, samples_per_symbol, n_pol", [
    (1000, 4, 16, -1),
    (1000, 4, 16, 0),
    (1000, 4, 16, 1.5),
    (1000, 2, 8, 3),
    (1000, 2, 8, np.inf),
])
def test_other_pols(n_symbols, bits_per_symbol, samples_per_symbol, n_pol):
    with pytest.raises(SignalError):
        SignalGeometry(n_symbols, bits_per_symbol, samples_per_symbol, n_pol)

@pytest.mark.parametrize("n_symbols, bits_per_symbol, samples_per_symbol, n_pol", [
    (1000, 4, 0, 2),
    (1000, 4, -1, 2),
    (1000, 2, -16, 1),
    (10, 6, 0, 1),
])
def test_geometry_refuse_invalid_samples_per_symbol(n_symbols, bits_per_symbol, samples_per_symbol,
                                                    n_pol):
    with pytest.raises(SignalError, match="samples_per_symbol"):
        SignalGeometry(n_symbols, bits_per_symbol, samples_per_symbol, n_pol)

@pytest.mark.parametrize("n_sym, bits_per_symbol, samples_per_symbol, n_pol, shape", [
    (8, 4, 16, 2, (2, 32)),
    (8, 4, 16, 1, (1, 32)),
    (8, 2, 1, 1, (1, 16)),
    (100, 6, 2, 2, (2, 600)),
])
def test_bits_accept_right_shape(n_sym, bits_per_symbol, samples_per_symbol, n_pol, shape):
    geo = SignalGeometry(n_sym, bits_per_symbol, samples_per_symbol, n_pol)
    b = Bits(np.zeros(shape, np.uint8), geo)
    assert b.data.size == geo.n_bits

@pytest.mark.parametrize("n_sym, bits_per_symbol, samples_per_symbol, n_pol, shape", [
    (8, 4, 16, 1, (1, 31)),
    (8, 4, 16, 2, (2, 64)),
    (8, 4, 16, 2, (1, 32)),
    (8, 2, 1, 1, (16,)),
    (8, 2, 1, 2, (16, 2)),
])
def test_bits_refuse_wrong_shape(n_sym, bits_per_symbol, samples_per_symbol, n_pol, shape):
    geo = SignalGeometry(n_sym, bits_per_symbol, samples_per_symbol, n_pol)
    with pytest.raises(SignalError, match="Bits"):
        Bits(np.zeros(shape, np.uint8), geo)

@pytest.mark.parametrize("n_pol, n_samples, sampling_rate, n, domain, n_sym, bits_per_sym, sps", [
    (2, 128, 1e12, 128, Domain.ELECTRICAL, 8, 4, 16),
    (2, 128, 1e12, 128, Domain.OPTICAL, 8, 4, 16),
    (1, 128, 1e12, 128, Domain.ELECTRICAL, 8, 4, 16),
])
def test_waveform_refuse_real_array(n_pol, n_samples, sampling_rate, n, domain, n_sym, bits_per_sym,
                                    sps):
    with pytest.raises(SignalError, match="complexo"):
        _wf(np.ones((n_pol, n_samples), float), sampling_rate,
            n, domain,
            n_sym,
            bits_per_sym,
            sps)

@pytest.mark.parametrize("n_pol, n_samples, sampling_rate, n, domain, n_sym, bits_per_sym, sps", [
    (2, 100, 1e12, 128, Domain.ELECTRICAL, 8, 4, 16),
    (2, 127, 1e12, 128, Domain.ELECTRICAL, 8, 4, 16),
    (2, 129, 1e12, 128, Domain.ELECTRICAL, 8, 4, 16),
])
def test_waveform_refuse_wrong_number_of_samples(n_pol, n_samples, sampling_rate, n, domain, n_sym, bits_per_sym, sps):
    with pytest.raises(SignalError, match="nao batem com a grade"):
        _wf(np.ones((n_pol, n_samples), complex), sampling_rate, n, domain, n_sym, bits_per_sym, sps)

@pytest.mark.parametrize("amplitudes, n_pol, power", [
    ([1, 2], 2, 5),
    ([1], 1, 1),
    ([2], 1, 4),
    ([1j, 2j], 2, 5),
    ([3 + 4j, 0], 2, 25),
    ([0, 3 + 4j], 2, 25),
])
@pytest.mark.parametrize("n", [128, 1000])
def test_waveform_power_sums_both_polarizations(amplitudes, n_pol, power, n):
    s = np.array([np.full(n, a, dtype=complex) for a in amplitudes])
    x = _wf(s, 1e12, n, Domain.OPTICAL, 8, 4, 16)
    assert (x.n_pol, x.geometry.n_pol) == (n_pol, n_pol)
    assert x.power == approx(power)

@pytest.mark.parametrize("domain, required", [
    (Domain.OPTICAL, Domain.ELECTRICAL),
    (Domain.ELECTRICAL, Domain.OPTICAL),
])
def test_waveform_preconditioning(domain, required):
    w = _wf(np.ones((2, 128), complex), 1e12, 128, domain, 8, 4, 16)
    with pytest.raises(SignalError, match=f"espera entrada {required.value}"):
        w.require(required, "bloco")
    w.require(domain, "bloco")

@pytest.mark.parametrize("n_sym, samples_per_symbol, n_pol, symbol_rate, bits_per_symbol, rate", [
    (100, 2, 2, 59.84e9, 4, 119.68e9),
    (1000, 2, 2, 59.84e9, 4, 119.68e9),
    (100, 2, 1, 59.84e9, 4, 119.68e9),
    (100, 2, 2, 59.84e9, 6, 119.68e9),
    (100, 1, 2, 59.84e9, 4, 59.84e9),
    (100, 2, 2, 32e9, 4, 64e9),
])
def test_rate_digital_outside_grid(n_sym, samples_per_symbol, n_pol, symbol_rate, bits_per_symbol,
                                   rate):
    d = _dig(n_sym, samples_per_symbol, n_pol, symbol_rate, bits_per_symbol)
    assert d.sampling_rate == approx(rate)

@pytest.mark.parametrize("n_pol, n_samples, symbol_rate, bits_per_symbol", [
    (2, 150, 59.84e9, 4),
    (2, 201, 59.84e9, 4),
    (2, 199, 32e9, 4),
    (1, 201, 59.84e9, 4),
    (2, 100, 59.84e9, 6),
])
def test_signal_off_the_simulation_grid_refuses_samples_that_miss_its_grid(
        n_pol, n_samples, symbol_rate, bits_per_symbol):
    geo = SignalGeometry(100, bits_per_symbol, 2, n_pol)
    with pytest.raises(SignalError, match="grade"):
        Signal(np.zeros((n_pol, n_samples), complex), TimeGrid(2 * symbol_rate, 200),
               Domain.ELECTRICAL, geo, symbol_rate=symbol_rate)

@pytest.mark.parametrize("n_sym, samples_per_symbol, n_pol, symbol_rate, dtype, exp", [
    (8, 2, 1, 0.0, complex, "symbol_rate"),
    (8, 2, 2, -1e9, complex, "symbol_rate"),
    (100, 1, 2, -59.84e9, complex, "symbol_rate"),
    (8, 2, 1, 1e9, float, "complexo"),
    (100, 2, 2, 59.84e9, np.float32, "complexo"),
])
def test_digital_refuse_invalid_input(n_sym, samples_per_symbol, n_pol, symbol_rate, dtype, exp):
    geo = SignalGeometry(n_sym, 4, samples_per_symbol, n_pol)
    with pytest.raises(SignalError, match=exp):
        Signal.at_rate(np.zeros((n_pol, n_sym * samples_per_symbol), dtype), symbol_rate, geo)

@pytest.mark.parametrize("n_sym, samples_per_symbol, n_pol, symbol_rate, bits_per_symbol, resolution_bits", [
    (100, 2, 2, 59.84e9, 4, 0),
    (100, 2, 2, 59.84e9, 4, -1),
    (100, 2, 1, 32e9, 2, 0),
    (1000, 1, 2, 59.84e9, 6, -8),
])
def test_digital_refuse_invalid_resolution(n_sym, samples_per_symbol, n_pol, symbol_rate,
                                           bits_per_symbol, resolution_bits):
    with pytest.raises(SignalError, match="resolution_bits"):
        _dig(n_sym, samples_per_symbol, n_pol, symbol_rate, bits_per_symbol,
             resolution_bits=resolution_bits)

@pytest.mark.parametrize("n_sym, samples_per_symbol, n_pol, symbol_rate, bits_per_symbol", [
    (100, 2, 2, 59.84e9, 4),
    (100, 2, 1, 59.84e9, 4),
    (1000, 1, 2, 32e9, 2),
    (10, 16, 2, 59.84e9, 6),
])
def test_digital_without_quantization_and_default(n_sym, samples_per_symbol, n_pol, symbol_rate,
                                                  bits_per_symbol):
    d = _dig(n_sym, samples_per_symbol, n_pol, symbol_rate, bits_per_symbol)
    assert d.resolution_bits is None

@pytest.mark.parametrize("n_sym, samples_per_symbol, n_pol, offset", [
    (4, 2, 1, 0),
    (4, 2, 1, 1),
    (4, 2, 2, 0),
    (8, 4, 2, 3),
    (4, 1, 1, 0),
])
def test_digital_extract_symbol_samples(n_sym, samples_per_symbol, n_pol, offset):
    n = n_sym * samples_per_symbol
    s = np.arange(n_pol * n, dtype=complex).reshape(n_pol, n)
    d = Signal.at_rate(s, 59.84e9, SignalGeometry(n_sym, 4, samples_per_symbol, n_pol))
    expected = [[p * n + offset + k * samples_per_symbol for k in range(n_sym)]
                for p in range(n_pol)]
    np.testing.assert_array_equal(d.symbol_samples(offset), expected)

@pytest.mark.parametrize("n_pol, domain, reference_offset, channel_id", [
    (1, Domain.OPTICAL, 0.0, None),
    (2, Domain.OPTICAL, 75e9, 3),
    (1, Domain.ELECTRICAL, 0.0, 0),
])
def test_with_samples_keeps_metadata(n_pol, domain, reference_offset, channel_id):
    w = Signal(np.ones((n_pol, 128), complex), TimeGrid(1e12, 128), domain,
               SignalGeometry(8, 4, 16, n_pol), reference_offset=reference_offset,
               channel_id=channel_id)
    new = w.with_samples(2 * w.samples)
    assert (new.domain, new.reference_offset, new.channel_id) == \
        (domain, reference_offset, channel_id)
    assert np.all(w.samples == 1) and np.all(new.samples == 2)


@pytest.mark.parametrize("n_sym, samples_per_symbol, n_pol, symbol_rate", [
    (100, 2, 2, 59.84e9),
    (100, 1, 1, 32e9),
    (50, 4, 2, 10e9),
])
@pytest.mark.parametrize("resolution_bits", [None, 6])
def test_at_rate_builds_its_own_electrical_grid(n_sym, samples_per_symbol, n_pol, symbol_rate,
                                                resolution_bits):
    d = _dig(n_sym, samples_per_symbol, n_pol, 4, 4, resolution_bits=resolution_bits)
    d = Signal.at_rate(d.samples, symbol_rate, d.geometry, resolution_bits=resolution_bits)
    assert d.grid == TimeGrid(samples_per_symbol * symbol_rate, n_sym * samples_per_symbol)
    assert (d.domain, d.symbol_rate, d.resolution_bits, d.reference_offset) == \
        (Domain.ELECTRICAL, symbol_rate, resolution_bits, 0.0)


@pytest.mark.parametrize("n_pol, domain", [(1, Domain.OPTICAL), (2, Domain.ELECTRICAL)])
@pytest.mark.parametrize("n", [128, 256])
def test_signal_on_a_grid_has_no_symbol_rate_by_default(n_pol, domain, n):
    w = _wf(np.ones((n_pol, n), complex), 1e12, n, domain, 8, 4, 16)
    assert w.symbol_rate is None
    assert w.sampling_rate == w.grid.sampling_rate == 1e12


@pytest.mark.parametrize("rate, n, other", [
    (1e12, 128, TimeGrid(1e12, 128)),
    (64e9, 256, TimeGrid(64e9, 256)),
])
@pytest.mark.parametrize("t0", [0.0, 1e-9])
def test_grids_compare_by_value(rate, n, other, t0):
    assert (TimeGrid(rate, n, t0) == other) == (t0 == 0.0)

