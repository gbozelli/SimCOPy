import numpy as np
import pytest
from simcopy.kernels.measurement.information import information_rates, measure_information
from simcopy.kernels.common.mapping import BITS_PER_SYMBOL, constellation, map_bits


def _channel(name, snr_db, n=20_000, seed=0):
    rng = np.random.default_rng(seed)
    c = constellation(name)
    x = map_bits(rng.integers(0, 2, n * BITS_PER_SYMBOL[name]), name)
    s2 = np.mean(np.abs(c)**2) / 10**(snr_db / 10)
    y = x + np.sqrt(s2 / 2) * (rng.standard_normal(n) + 1j * rng.standard_normal(n))
    return y, x, c, s2

def _bpsk_mi(s2):
    z, w = np.polynomial.hermite_e.hermegauss(200)
    n = np.sqrt(s2 / 2) * z
    return 1 - np.sum(w * np.log2(1 + np.exp(-4 * (1 + n) / s2))) / np.sqrt(2 * np.pi)

@pytest.mark.parametrize("name", list(BITS_PER_SYMBOL))
@pytest.mark.parametrize("chunk", [1000, 16384])
def test_noiseless_gives_bits_per_symbol(name, chunk):
    _, x, c, _ = _channel(name, 30)
    mi, gmi = information_rates(x, x, c, chunk=chunk)
    assert (mi, gmi) == (BITS_PER_SYMBOL[name], BITS_PER_SYMBOL[name])

@pytest.mark.parametrize("name", list(BITS_PER_SYMBOL))
@pytest.mark.parametrize("snr_db", [0.0, 6.0, 12.0, 18.0])
def test_gmi_below_mi_below_k(name, snr_db):
    y, x, c, _ = _channel(name, snr_db)
    mi, gmi = information_rates(y, x, c)
    assert gmi <= mi + 1e-9
    assert mi <= BITS_PER_SYMBOL[name] + 1e-9

@pytest.mark.parametrize("snr_db", [-3.0, 0.0, 3.0, 6.0])
@pytest.mark.parametrize("seed", [0, 1])
def test_bpsk_matches_quadrature(snr_db, seed):
    y, x, c, s2 = _channel("BPSK", snr_db, n=100_000, seed=seed)
    mi, gmi = information_rates(y, x, c, noise_variance=s2)
    assert mi == pytest.approx(_bpsk_mi(s2), abs=0.01)
    assert gmi == pytest.approx(mi, abs=1e-12)

@pytest.mark.parametrize("snr_db", [0.0, 5.0])
def test_qpsk_is_two_bpsk(snr_db):
    y, x, c, s2 = _channel("QPSK", snr_db, n=100_000)
    mi, gmi = information_rates(y, x, c, noise_variance=s2)
    assert mi == pytest.approx(2 * _bpsk_mi(s2), abs=0.02)
    assert gmi == pytest.approx(mi, abs=1e-12)

@pytest.mark.parametrize("name", ["16QAM", "64QAM"])
@pytest.mark.parametrize("snr_db", [2.0, 5.0])
def test_gmi_strictly_below_mi_for_qam(name, snr_db):
    y, x, c, s2 = _channel(name, snr_db, n=50_000)
    mi, gmi = information_rates(y, x, c, noise_variance=s2)
    assert gmi < mi - 0.005

@pytest.mark.parametrize("name", ["QPSK", "16QAM"])
@pytest.mark.parametrize("chunk", [100, 4096, 16384, 10**6])
def test_chunk_does_not_change_result(name, chunk):
    y, x, c, _ = _channel(name, 8.0, n=5000)
    assert information_rates(y, x, c, chunk=chunk) == pytest.approx(information_rates(y, x, c), abs=1e-10)

@pytest.mark.parametrize("name", ["QPSK", "16QAM"])
@pytest.mark.parametrize("snr_db", [3.0, 15.0])
def test_mi_grows_with_snr(name, snr_db):
    low = information_rates(*_channel(name, snr_db)[:3])[0]
    high = information_rates(*_channel(name, snr_db + 3)[:3])[0]
    assert high > low

@pytest.mark.parametrize("size", [3, 6, 12])
def test_constellation_must_be_power_of_two(size):
    with pytest.raises(ValueError):
        information_rates(np.zeros(4), np.zeros(4), np.arange(size))


@pytest.mark.parametrize("name", ["BPSK", "QPSK", "16QAM", "64QAM"])
@pytest.mark.parametrize("snr_db", [[8.0], [8.0, 14.0]])
def test_measure_information_is_the_rate_of_each_polarization(name, snr_db):
    rng = np.random.default_rng(3)
    k = BITS_PER_SYMBOL[name]
    b = rng.integers(0, 2, (len(snr_db), 2000 * k)).astype(np.uint8)
    pairs = [_channel(name, s, n=2000, seed=p) for p, s in enumerate(snr_db)]
    x = np.array([map_bits(row, name) for row in b])
    y = np.array([x[p] + pairs[p][0] - pairs[p][1] for p in range(len(snr_db))])
    m = measure_information(y, b, name)
    rates = [information_rates(y[p], x[p], constellation(name)) for p in range(len(snr_db))]
    assert m.mi_pol == pytest.approx([r[0] for r in rates], abs=0)
    assert m.gmi_pol == pytest.approx([r[1] for r in rates], abs=0)
    assert (m.mi, m.gmi) == pytest.approx((np.mean(m.mi_pol), np.mean(m.gmi_pol)), rel=1e-12)
    assert m.gmi <= m.mi + 1e-9 <= k + 1e-9
