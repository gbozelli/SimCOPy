import numpy as np
import pytest
from simcopy.kernels.decision import (ber_from_q, optimal_threshold, level_statistics, q_factor,
                                      measure_ook, measure_pam)
from simcopy.kernels.mapping import index_to_gray


def _ook(n_bits, sps, delay, sigma1, sigma0, seed=0, one=1.0, zero=0.1):
    rng = np.random.default_rng(seed)
    bits = rng.integers(0, 2, n_bits)
    level = np.where(bits == 1, one, zero)
    sigma = np.where(bits == 1, sigma1, sigma0)
    x = np.repeat(level + sigma * rng.standard_normal(n_bits), sps)
    x = np.where(np.arange(x.size) % sps == 0, x, x + 0.3 * rng.standard_normal(x.size))
    return np.roll(x, delay), bits

def _pam(n_sym, k, sps, delay, sigma, seed=0):
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, 2**k, n_sym)
    bits = index_to_gray(idx, k).ravel()
    level = idx / (2**k - 1) + sigma * rng.standard_normal(n_sym)
    x = np.repeat(level, sps)
    x = np.where(np.arange(x.size) % sps == 0, x, x + 0.1 * rng.standard_normal(x.size))
    return np.roll(x, delay), bits, idx

@pytest.mark.parametrize("q, ber", [(0.0, 0.5), (1.0, 0.15865525393145707), (6.0, 9.865876450376946e-10),
                                    (7.0, 1.279812543885835e-12)])
def test_ber_from_q(q, ber):
    assert ber_from_q(q) == pytest.approx(ber, abs=0, rel=1e-12)

@pytest.mark.parametrize("i1, i0, s1, s0, expected", [
    (1.0, 0.0, 0.1, 0.1, 0.5), (1.0, 0.0, 0.3, 0.1, 0.25), (2.0, 1.0, 0.0, 0.0, 1.5),
    (1.0, 0.2, 0.2, 0.0, 0.6), (1.0, 0.2, 0.0, 0.2, 0.6), (1.0, 0.2, 0.2, 1e-17, 0.6),
    (1.0, 0.2, 1e-17, 0.2, 0.6),
])
def test_optimal_threshold(i1, i0, s1, s0, expected):
    assert optimal_threshold(i1, i0, s1, s0) == pytest.approx(expected, abs=1e-15)

@pytest.mark.parametrize("i1, i0, s1, s0", [(1.0, 0.0, 0.1, 0.1), (1.0, 0.2, 0.15, 0.05)])
def test_threshold_has_same_q_on_both_sides(i1, i0, s1, s0):
    th = optimal_threshold(i1, i0, s1, s0)
    q = q_factor(i1, i0, s1, s0)
    assert (i1 - th) / s1 == pytest.approx(q, rel=1e-12)
    assert (th - i0) / s0 == pytest.approx(q, rel=1e-12)

@pytest.mark.parametrize("i1, i0, s1, s0, expected", [(1.0, 0.0, 0.1, 0.1, 5.0), (1.0, 0.0, 0.0, 0.0, np.inf)])
def test_q_factor(i1, i0, s1, s0, expected):
    assert q_factor(i1, i0, s1, s0) == expected

@pytest.mark.parametrize("seed", [0, 1])
def test_level_statistics(seed):
    rng = np.random.default_rng(seed)
    bits = rng.integers(0, 2, 1000).astype(bool)
    s = np.where(bits, 1.0, 0.0) + 0.1 * rng.standard_normal(1000)
    i1, i0, s1, s0 = level_statistics(s, bits)
    assert (i1, i0, s1, s0) == pytest.approx((s[bits].mean(), s[~bits].mean(), s[bits].std(), s[~bits].std()))

@pytest.mark.parametrize("sps", [4, 8, 16])
@pytest.mark.parametrize("delay", [0, 3, 7])
@pytest.mark.parametrize("sigmas", [(0.12, 0.08), (0.1, 0.1)])
def test_measure_ook_recovers_q_and_delay(sps, delay, sigmas):
    x, bits = _ook(20_000, sps, delay, *sigmas)
    m = measure_ook(x, bits, sps, guard=10)
    assert m.delay == delay
    assert m.q == pytest.approx(0.9 / sum(sigmas), rel=0.03)
    assert m.n_bits == 20_000 - 20
    assert m.ber_q == pytest.approx(float(ber_from_q(m.q)), rel=1e-12)

@pytest.mark.parametrize("seed", [0, 1, 2])
def test_measure_ook_counts_errors(seed):
    x, bits = _ook(100_000, 4, 1, 0.3, 0.3, seed=seed)
    m = measure_ook(x, bits, 4, guard=0)
    assert m.ber_counted == pytest.approx(m.ber_q, rel=0.1)
    assert m.errors == round(m.ber_counted * m.n_bits)

@pytest.mark.parametrize("guard", [500, 1000])
def test_measure_ook_refuses_guard_too_large(guard):
    x, bits = _ook(1000, 4, 0, 0.1, 0.1)
    with pytest.raises(ValueError):
        measure_ook(x, bits, 4, guard)

@pytest.mark.parametrize("level", [0, 1])
def test_measure_ook_refuses_single_level(level):
    with pytest.raises(ValueError):
        measure_ook(np.ones(400), np.full(100, level), 4, 0)

@pytest.mark.parametrize("sps", [4, 16])
@pytest.mark.parametrize("delay", [0, 5, -3])
@pytest.mark.parametrize("sigma", [0.03, 0.05])
def test_measure_pam4(sps, delay, sigma):
    x, bits, idx = _pam(20_000, 2, sps, delay, sigma)
    m = measure_pam(x, bits, 2, sps, guard=8)
    assert m.delay == delay
    assert m.levels == pytest.approx([0, 1 / 3, 2 / 3, 1], abs=3e-3)
    assert m.eye_q == pytest.approx(np.full(3, (1 / 3) / (2 * sigma)), rel=0.05)
    assert m.q == min(m.eye_q)
    assert m.n_bits == 2 * (20_000 - 16)

@pytest.mark.parametrize("seed", [0, 1])
def test_measure_pam4_ber_from_eyes(seed):
    x, bits, _ = _pam(200_000, 2, 4, 0, 0.1, seed)
    m = measure_pam(x, bits, 2, 4, guard=0)
    expected_ser = np.sum(2 * ber_from_q(np.array(m.eye_q))) / 4
    assert m.ber_q == pytest.approx(expected_ser / 2, rel=1e-12)
    assert m.ber_counted == pytest.approx(m.ber_q, rel=0.1)
    assert m.ser == pytest.approx(expected_ser, rel=0.1)

@pytest.mark.parametrize("k", [1, 2, 3])
def test_measure_pam_with_little_noise_has_no_errors(k):
    x, bits, _ = _pam(4000, k, 4, 2, 1e-3)
    m = measure_pam(x, bits, k, 4, guard=4)
    assert m.errors == 0 and m.symbol_errors == 0

@pytest.mark.parametrize("seed", [0, 1])
def test_noiseless_one_level_is_decided_right(seed):
    rng = np.random.default_rng(seed)
    bits = rng.integers(0, 2, 2000)
    x = np.where(bits == 1, 1.0, 0.1 + 0.02 * rng.standard_normal(2000))
    m = measure_ook(x, bits, 1, guard=0)
    assert m.errors == 0
