import numpy as np
import pytest

from simcopy.components.measurement.aligner import TransmittedAligner
from simcopy.components.measurement.meters import (BlindMeter, CoherentMeter, InformationMeter,
                                                  OOKMeter, PAMMeter, SymbolMeter)
from simcopy.core.grid import TimeGrid
from simcopy.core.signals import Bits, DigitalSignal, Domain, SignalError, SignalGeometry, Waveform
from simcopy.kernels.common.mapping import BITS_PER_SYMBOL, map_bits, pam_drive_levels
from simcopy.kernels.measurement.coherent import (measure_blind, measure_coherent,
                                                  measure_data_aided, normalized_symbols)
from simcopy.kernels.measurement.information import measure_information
from simcopy.kernels.measurement.imdd import measure_ook, measure_pam

RS = 10e9
N_SYM = 512


def bits(k, n_pol=1, seed=0):
    data = np.random.default_rng(seed).integers(0, 2, (n_pol, N_SYM * k), dtype=np.uint8)
    g = SignalGeometry(n_symbols=N_SYM, bits_per_symbol=k, samples_per_symbol=8, n_pol=n_pol)
    return Bits(data=data, geometry=g)


def waveform(rows, sps):
    g = SignalGeometry(n_symbols=N_SYM, bits_per_symbol=1, samples_per_symbol=sps,
                       n_pol=rows.shape[0])
    return Waveform(samples=rows.astype(complex), grid=TimeGrid(RS * sps, rows.shape[1]),
                    domain=Domain.ELECTRICAL, geometry=g)


def digital(rows):
    g = SignalGeometry(n_symbols=rows.shape[1], bits_per_symbol=2, samples_per_symbol=1,
                       n_pol=rows.shape[0])
    return DigitalSignal(samples=np.asarray(rows, dtype=complex), symbol_rate=RS, geometry=g)


def noise(shape, scale, seed):
    rng = np.random.default_rng(seed)
    return scale * (rng.standard_normal(shape) + 1j * rng.standard_normal(shape))


@pytest.mark.parametrize("k", [1, 2])
@pytest.mark.parametrize("sps", [4, 8])
@pytest.mark.parametrize("guard", [0, 16])
def test_imdd_meters_match_the_kernels(k, sps, guard):
    b = bits(k)
    current = np.repeat(pam_drive_levels(b.data[0], k), sps)[None, :]
    current = current + noise(current.shape, 0.02, 1).real
    x = waveform(current, sps)
    if k == 1:
        expected = measure_ook(current[0], b.data[0], sps, guard=guard)
        assert OOKMeter(sps, guard)([x, b], None) == expected
    else:
        expected = measure_pam(current[0], b.data[0], k, sps, guard=guard)
        assert PAMMeter(k, sps, guard)([x, b], None) == expected


@pytest.mark.parametrize("modulation", ["BPSK", "QPSK", "16QAM"])
@pytest.mark.parametrize("sps", [2, 4])
@pytest.mark.parametrize("guard", [0, 16])
def test_coherent_meter_matches_the_kernel(modulation, sps, guard):
    b = bits(BITS_PER_SYMBOL[modulation])
    signal = np.repeat(map_bits(b.data[0], modulation), sps)[None, :]
    signal = signal * np.exp(0.3j) + noise(signal.shape, 0.03, 2)
    expected = measure_coherent(signal[0], b.data[0], modulation, sps, guard=guard)
    assert CoherentMeter(modulation, sps, guard)([waveform(signal, sps), b], None) == expected


@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("guard", [8, 32])
def test_symbol_meter_matches_the_kernel(modulation, n_pol, guard):
    sps = 2
    b = bits(BITS_PER_SYMBOL[modulation], n_pol)
    a = np.array([map_bits(row, modulation) for row in b.data])
    signal = np.repeat(a, sps, axis=1) + noise((n_pol, N_SYM * sps), 0.02, 3)
    y = a[:, guard:N_SYM - guard] + noise((n_pol, N_SYM - 2 * guard), 0.02, 4)
    expected = measure_data_aided(y, signal, b.data, modulation, sps, guard)
    meter = SymbolMeter(modulation, sps, guard)
    assert meter([digital(y), b, waveform(signal, sps)], None) == expected


@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("lag", [0, 3])
def test_blind_meter_redoes_the_alignment(modulation, n_pol, lag):
    b = bits(BITS_PER_SYMBOL[modulation], n_pol)
    a = np.array([map_bits(row, modulation) for row in b.data])
    received = np.roll(a, lag, axis=1)[::-1] * 1j + noise(a.shape, 0.02, 5)
    m = BlindMeter(modulation, 16)([digital(received), b], None)
    assert m == measure_blind(received, b.data, modulation, 16)[0]
    assert (m.delay, m.errors) == (lag, 0)


@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("guard", [0, 16])
def test_aligner_gives_the_symbols_the_blind_meter_measures(modulation, n_pol, guard):
    b = bits(BITS_PER_SYMBOL[modulation], n_pol)
    a = np.array([map_bits(row, modulation) for row in b.data])
    received = np.roll(a, 2, axis=1) * -1 + noise(a.shape, 0.02, 6)
    y = TransmittedAligner(modulation, guard)([digital(received), digital(a)], None)
    expected = measure_blind(received, b.data, modulation, guard)[1]
    assert y.samples == pytest.approx(expected, abs=0)
    assert (y.samples_per_symbol, y.geometry.n_symbols) == (1, N_SYM - 2 * guard)


@pytest.mark.parametrize("meter, n", [(OOKMeter(8, 0), 2), (PAMMeter(2, 8, 0), 2),
                                      (CoherentMeter("QPSK", 8, 0), 2),
                                      (SymbolMeter("QPSK", 2, 0), 3), (BlindMeter("QPSK", 0), 2),
                                      (InformationMeter("QPSK", 2, 0), 2)])
@pytest.mark.parametrize("given", [1, 4])
def test_meters_refuse_the_wrong_number_of_inputs(meter, n, given):
    with pytest.raises(SignalError, match=f"espera {n} entradas"):
        meter([None] * given, None)


@pytest.mark.parametrize("modulation", ["QPSK", "16QAM"])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("guard", [0, 16])
def test_information_meter_on_aligned_symbols(modulation, n_pol, guard):
    k = BITS_PER_SYMBOL[modulation]
    b = bits(k, n_pol)
    a = np.array([map_bits(row, modulation) for row in b.data])
    y = a[:, guard:N_SYM - guard] + noise((n_pol, N_SYM - 2 * guard), 0.05, 7)
    m = InformationMeter(modulation, 2, guard)([digital(y), b], None)
    assert m == measure_information(y, b.data[:, guard * k:(N_SYM - guard) * k], modulation)
    assert len(m.mi_pol) == len(m.gmi_pol) == n_pol


@pytest.mark.parametrize("modulation", ["BPSK", "QPSK", "16QAM"])
@pytest.mark.parametrize("sps", [2, 4])
@pytest.mark.parametrize("guard", [0, 16])
def test_information_meter_samples_the_current_without_dsp(modulation, sps, guard):
    b = bits(BITS_PER_SYMBOL[modulation])
    signal = np.repeat(map_bits(b.data[0], modulation), sps)[None, :]
    signal = signal * np.exp(0.3j) + noise(signal.shape, 0.03, 8)
    y, b_m, *_ = normalized_symbols(signal[0], b.data[0], modulation, sps, guard)
    m = InformationMeter(modulation, sps, guard)([waveform(signal, sps), b], None)
    assert m == measure_information(y, b_m, modulation)


@pytest.mark.parametrize("guard", [0, 16])
@pytest.mark.parametrize("missing", [1, 5])
def test_information_meter_refuses_a_wrong_number_of_symbols(guard, missing):
    b = bits(2)
    a = map_bits(b.data[0], "QPSK")[None, :N_SYM - 2 * guard - missing]
    with pytest.raises(SignalError, match="sem as guardas"):
        InformationMeter("QPSK", 2, guard)([digital(a), b], None)
