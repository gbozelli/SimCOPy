import numpy as np
import pytest
from simcopy.kernels.electrical import pam_drive_levels, nrz


@pytest.mark.parametrize("bits", [[0, 1, 1, 0], [1], [0, 0, 0], [1, 0, 1, 1, 0, 1]])
def test_ook_levels_are_the_bits(bits):
    assert pam_drive_levels(bits, 1) == pytest.approx(np.array(bits, dtype=float), abs=0)

@pytest.mark.parametrize("pairs, levels", [
    ([0, 0], [0.0]), ([0, 1], [1 / 3]), ([1, 1], [2 / 3]), ([1, 0], [1.0]),
    ([0, 0, 1, 0, 0, 1, 1, 1], [0.0, 1.0, 1 / 3, 2 / 3]),
])
def test_pam4_levels_follow_gray_code(pairs, levels):
    assert pam_drive_levels(pairs, 2) == pytest.approx(levels, abs=1e-15)

@pytest.mark.parametrize("k", [2, 3])
@pytest.mark.parametrize("seed", [0, 1])
def test_neighbor_levels_differ_by_one_bit(k, seed):
    from simcopy.kernels.mapping import index_to_gray
    words = index_to_gray(np.arange(2**k), k)
    levels = pam_drive_levels(words.ravel(), k)
    assert levels == pytest.approx(np.arange(2**k) / (2**k - 1), abs=1e-15)
    assert np.all(np.sum(words[1:] != words[:-1], axis=1) == 1)

@pytest.mark.parametrize("n_bits, k", [(3, 2), (5, 2), (7, 3)])
def test_incomplete_symbol_is_refused(n_bits, k):
    with pytest.raises(ValueError):
        pam_drive_levels(np.zeros(n_bits, dtype=int), k)

@pytest.mark.parametrize("levels", [[0.0, 1.0, 0.5], [1.0], [0.2, 0.2, 0.9, 0.0]])
@pytest.mark.parametrize("sps", [1, 4, 16])
def test_nrz_repeats_each_level(levels, sps):
    assert np.array_equal(nrz(levels, sps), np.repeat(levels, sps))

@pytest.mark.parametrize("extra", [0, 1, 37])
@pytest.mark.parametrize("sps", [2, 8])
def test_nrz_pads_with_last_level(extra, sps):
    levels = [0.0, 1.0, 0.25]
    x = nrz(levels, sps, len(levels) * sps + extra)
    assert x.size == len(levels) * sps + extra
    assert np.array_equal(x[:len(levels) * sps], np.repeat(levels, sps))
    assert np.all(x[len(levels) * sps:] == 0.25)

@pytest.mark.parametrize("sps", [2, 8])
def test_nrz_refuses_short_window(sps):
    with pytest.raises(ValueError):
        nrz([0.0, 1.0, 0.0], sps, 3 * sps - 1)
