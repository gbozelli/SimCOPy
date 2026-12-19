import numpy as np
import pytest
from simcopy.kernels.link.polarization import axes_rotation, combine, port_matrix, split


def field(seed, n=256):
    rng = np.random.default_rng(seed)
    return rng.standard_normal((2, n)) + 1j * rng.standard_normal((2, n))


@pytest.mark.parametrize("seed", [0, 1])
@pytest.mark.parametrize("n", [16, 256])
def test_ideal_splitter_and_combiner_change_nothing(seed, n):
    x = field(seed, n)
    assert np.array_equal(split(x, 0.0, np.inf, 0.0), x)
    assert np.array_equal(combine(x, 0.0, np.inf, 0.0), x)


@pytest.mark.parametrize("er_db", [10.0, 20.0, 30.0])
@pytest.mark.parametrize("angle", [0.0, 0.3])
def test_crosstalk_is_the_extinction_ratio(er_db, angle):
    x = axes_rotation(angle).T @ np.vstack([np.ones(64), np.zeros(64)]).astype(complex)
    ports = split(x, angle, er_db, 0.0)
    ratio = np.mean(np.abs(ports[1]) ** 2) / np.mean(np.abs(ports[0]) ** 2)
    assert ratio == pytest.approx(10 ** (-er_db / 10), rel=1e-9)


@pytest.mark.parametrize("il_db", [0.5, 3.0])
@pytest.mark.parametrize("angle", [0.0, 0.7])
@pytest.mark.parametrize("seed", [0, 1])
def test_insertion_loss_scales_the_power(il_db, angle, seed):
    x = field(seed)
    power = np.sum(np.abs(x) ** 2)
    for y in (split(x, angle, np.inf, il_db), combine(x, angle, np.inf, il_db)):
        assert np.sum(np.abs(y) ** 2) == pytest.approx(power * 10 ** (-il_db / 10), rel=1e-12)


@pytest.mark.parametrize("angle", [0.0, np.pi / 4, 1.1])
@pytest.mark.parametrize("seed", [0, 1])
def test_combiner_undoes_the_ideal_splitter_at_the_same_angle(angle, seed):
    x = field(seed)
    assert combine(split(x, angle, np.inf, 0.0), angle, np.inf, 0.0) == \
        pytest.approx(x, abs=1e-12)


@pytest.mark.parametrize("angle", [np.pi / 4, -np.pi / 4])
@pytest.mark.parametrize("er_db", [np.inf, 20.0])
def test_splitter_at_45_degrees_divides_x_in_half(angle, er_db):
    x = np.vstack([np.ones(32), np.zeros(32)]).astype(complex)
    ports = split(x, angle, er_db, 0.0)
    assert np.mean(np.abs(ports[0]) ** 2) == pytest.approx(np.mean(np.abs(ports[1]) ** 2),
                                                           rel=1e-12)


@pytest.mark.parametrize("er_db, il_db", [(np.inf, 0.0), (20.0, 1.0), (15.0, 0.0)])
def test_port_matrix_is_symmetric(er_db, il_db):
    m = port_matrix(er_db, il_db)
    assert m[0, 1] == m[1, 0]
    assert m[0, 0] == m[1, 1] == pytest.approx(10 ** (-il_db / 20), rel=1e-12)
