import numpy as np
import pytest
from simcopy.config.channel import DCS_FORMATS, SQUARE_QAM_FORMATS
from simcopy.kernels.common.mapping import (BITS_PER_SYMBOL, ROTATIONAL_SYMMETRY, SQUARE_QAM,
                                            gray_to_index, index_to_gray, pam_levels, pam_decide,
                                            constellation, map_bits, demap, nearest_points,
                                            decision_components, pam_drive_levels)

FORMATS = list(BITS_PER_SYMBOL)


def _bits(name, n_sym, seed=0):
    return np.random.default_rng(seed).integers(0, 2, n_sym * BITS_PER_SYMBOL[name])

@pytest.mark.parametrize("k", [1, 2, 3, 4])
def test_gray_round_trip(k):
    idx = np.arange(2**k)
    assert np.array_equal(gray_to_index(index_to_gray(idx, k)), idx)

@pytest.mark.parametrize("k", [2, 3, 4])
def test_gray_neighbors_differ_by_one_bit(k):
    words = index_to_gray(np.arange(2**k), k)
    assert np.all(np.sum(words[1:] != words[:-1], axis=1) == 1)

@pytest.mark.parametrize("word, index", [((0, 0), 0), ((0, 1), 1), ((1, 1), 2), ((1, 0), 3),
                                         ((0, 1, 0), 3), ((1, 1, 0), 4), ((1, 0, 0), 7)])
def test_gray_literal(word, index):
    assert gray_to_index(np.array([word]))[0] == index

@pytest.mark.parametrize("k", [1, 2, 3])
def test_pam_levels_span_minus_one_to_one(k):
    levels = pam_levels(index_to_gray(np.arange(2**k), k), k)
    assert levels == pytest.approx(np.linspace(-1, 1, 2**k), abs=1e-15)

@pytest.mark.parametrize("k", [1, 2, 3])
@pytest.mark.parametrize("noise", [0.0, 0.3])
def test_pam_decide_picks_nearest(k, noise):
    m = 2**k
    idx = np.random.default_rng(k).integers(0, m, 1000)
    v = (2 * idx - (m - 1)) / (m - 1) + noise / (m - 1) * np.random.default_rng(1).uniform(-1, 1, 1000)
    assert np.array_equal(pam_decide(v, k), idx)

@pytest.mark.parametrize("name, size, energy", [("BPSK", 2, 1.0), ("QPSK", 4, 2.0),
                                                ("16QAM", 16, 10 / 9), ("64QAM", 64, 42 / 49)])
def test_constellation_size_and_energy(name, size, energy):
    c = constellation(name)
    assert c.size == size == np.unique(c).size
    assert np.mean(np.abs(c)**2) == pytest.approx(energy, abs=1e-12)
    assert np.max(np.abs(c.real)) == pytest.approx(1.0) and np.max(np.abs(c.imag)) <= 1.0

@pytest.mark.parametrize("name", FORMATS)
@pytest.mark.parametrize("seed", [0, 1])
def test_map_demap_round_trip(name, seed):
    b = _bits(name, 500, seed)
    assert np.array_equal(demap(map_bits(b, name), name), b)

@pytest.mark.parametrize("name", FORMATS)
def test_constellation_order_is_bit_value(name):
    k = BITS_PER_SYMBOL[name]
    c = constellation(name)
    for value in range(2**k):
        bits = (value >> np.arange(k - 1, -1, -1)) & 1
        assert map_bits(bits, name)[0] == c[value]

@pytest.mark.parametrize("name", ["QPSK", "16QAM", "64QAM"])
def test_nearest_neighbors_differ_by_one_bit(name):
    k = BITS_PER_SYMBOL[name]
    c = constellation(name)
    labels = (np.arange(c.size)[:, None] >> np.arange(k - 1, -1, -1)) & 1
    d = np.abs(c[:, None] - c[None, :])
    dmin = np.min(d[d > 0])
    i, j = np.nonzero(np.isclose(d, dmin))
    assert np.all(np.sum(labels[i] != labels[j], axis=1) == 1)

@pytest.mark.parametrize("name", FORMATS)
def test_rotational_symmetry(name):
    c = constellation(name)
    rotated = c * np.exp(2j * np.pi / ROTATIONAL_SYMMETRY[name])
    assert np.sort_complex(np.round(rotated, 12)) == pytest.approx(np.sort_complex(np.round(c, 12)), abs=1e-9)

@pytest.mark.parametrize("name", FORMATS)
@pytest.mark.parametrize("noise", [0.0, 0.05])
def test_nearest_points_matches_demap(name, noise):
    rng = np.random.default_rng(2)
    s = map_bits(_bits(name, 400, 3), name)
    y = s + noise * (rng.standard_normal(s.size) + 1j * rng.standard_normal(s.size))
    assert nearest_points(y, name) == pytest.approx(map_bits(demap(y, name), name), abs=1e-12)

@pytest.mark.parametrize("name", FORMATS)
@pytest.mark.parametrize("shape", [(2, 50), (5, 4, 10)])
def test_nearest_points_keeps_shape(name, shape):
    y = np.random.default_rng(4).standard_normal(shape) + 1j * np.random.default_rng(5).standard_normal(shape)
    assert nearest_points(y, name).shape == shape

@pytest.mark.parametrize("name", ["BPSK", "QPSK"])
@pytest.mark.parametrize("seed", [0, 1])
def test_decision_components(name, seed):
    b = _bits(name, 200, seed)
    values, high = decision_components(map_bits(b, name), b, name)
    assert values.size == high.size == b.size
    assert np.all(values[high] == 1.0) and np.all(values[~high] == -1.0)

@pytest.mark.parametrize("name", ["16QAM", "64QAM"])
def test_decision_components_refuse_multilevel(name):
    with pytest.raises(ValueError):
        decision_components(np.zeros(4), np.zeros(4 * BITS_PER_SYMBOL[name]), name)

@pytest.mark.parametrize("name", ["32QAM", "8PSK", "qpsk"])
def test_unknown_format(name):
    with pytest.raises(ValueError):
        constellation(name)

@pytest.mark.parametrize("name, n_bits", [("QPSK", 3), ("16QAM", 6), ("64QAM", 13)])
def test_incomplete_symbol(name, n_bits):
    with pytest.raises(ValueError):
        map_bits(np.zeros(n_bits, dtype=int), name)

@pytest.mark.parametrize("config, kernel", [
    (set(DCS_FORMATS), set(BITS_PER_SYMBOL)),
    (set(SQUARE_QAM_FORMATS), set(SQUARE_QAM)),
    ({k: m.bits_per_symbol for k, m in DCS_FORMATS.items()}, BITS_PER_SYMBOL),
])
def test_coherent_formats_match_mapping(config, kernel):
    assert config == kernel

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
    from simcopy.kernels.common.mapping import index_to_gray
    words = index_to_gray(np.arange(2**k), k)
    levels = pam_drive_levels(words.ravel(), k)
    assert levels == pytest.approx(np.arange(2**k) / (2**k - 1), abs=1e-15)
    assert np.all(np.sum(words[1:] != words[:-1], axis=1) == 1)

@pytest.mark.parametrize("n_bits, k", [(3, 2), (5, 2), (7, 3)])
def test_incomplete_symbol_is_refused(n_bits, k):
    with pytest.raises(ValueError):
        pam_drive_levels(np.zeros(n_bits, dtype=int), k)
