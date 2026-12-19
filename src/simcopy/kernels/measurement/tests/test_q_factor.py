import numpy as np
import pytest
from simcopy.kernels.measurement.q_factor import (ber_from_q, optimal_threshold, level_statistics,
                                                  q_factor)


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
