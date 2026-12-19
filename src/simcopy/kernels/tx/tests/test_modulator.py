import numpy as np
import pytest
from simcopy.kernels.tx.modulator import mzm_field, push_pull, iq_field, arcsin_predistortion

VPI = [2.5, 5.0]


@pytest.mark.parametrize("vpi", VPI)
@pytest.mark.parametrize("v", [0.0, 0.3, 1.0, -2.0])
@pytest.mark.parametrize("v_bias", [0.0, 1.0, 5.0])
def test_push_pull_transmission(vpi, v, v_bias):
    t = mzm_field(1.0, *push_pull(v, v_bias), vpi)
    assert abs(t)**2 == pytest.approx(np.cos(np.pi * (2 * v - v_bias) / (2 * vpi))**2, abs=1e-12)

@pytest.mark.parametrize("vpi", VPI)
@pytest.mark.parametrize("v_bias", [0.0, 2.5, 5.0])
def test_push_pull_has_no_chirp(vpi, v_bias):
    v = np.linspace(-vpi, vpi, 101)
    t = mzm_field(1.0, *push_pull(v, v_bias), vpi)
    assert np.all(np.abs(t.imag) < 1e-12)

@pytest.mark.parametrize("vpi", VPI)
@pytest.mark.parametrize("v1, v2", [(0.0, 0.0), (1.0, 0.0), (0.5, -0.5)])
def test_mzm_field_formula(vpi, v1, v2):
    field = 2.0 - 1.0j
    phi1, phi2 = np.pi * v1 / vpi, np.pi * v2 / vpi
    expected = field * np.cos((phi1 - phi2) / 2) * np.exp(1j * (phi1 + phi2) / 2)
    assert mzm_field(field, v1, v2, vpi) == pytest.approx(expected, abs=1e-12)

@pytest.mark.parametrize("a1, a2", [(0.5, 0.5), (0.6, 0.4), (0.5, 0.45)])
@pytest.mark.parametrize("vpi", VPI)
def test_unbalanced_arms_limit_extinction(a1, a2, vpi):
    t_null = mzm_field(1.0, *push_pull(0.0, vpi), vpi, a1, a2)
    assert abs(t_null) == pytest.approx(abs(a1 - a2), abs=1e-12)

@pytest.mark.parametrize("vpi", VPI)
@pytest.mark.parametrize("depth", [0.3, 0.8, 1.0])
@pytest.mark.parametrize("seed", [0, 1])
def test_predistortion_linearizes_field_at_null(vpi, depth, seed):
    s = np.random.default_rng(seed).uniform(-1, 1, 64)
    t = mzm_field(1.0, *push_pull(arcsin_predistortion(s, vpi, depth), vpi), vpi)
    assert t == pytest.approx(depth * s, abs=1e-12)

@pytest.mark.parametrize("vpi", VPI)
@pytest.mark.parametrize("depth", [0.5, 1.0])
@pytest.mark.parametrize("field", [1.0, 0.3 - 0.4j])
def test_iq_field_at_null_with_predistortion(vpi, depth, field):
    rng = np.random.default_rng(2)
    si, sq = rng.uniform(-1, 1, 64), rng.uniform(-1, 1, 64)
    out = iq_field(field, arcsin_predistortion(si, vpi, depth), arcsin_predistortion(sq, vpi, depth),
                   vpi, vpi, np.pi / 2)
    assert out == pytest.approx(0.5 * field * depth * (si + 1j * sq), abs=1e-12)

@pytest.mark.parametrize("theta", [np.pi / 2, -np.pi / 2, 1.4])
@pytest.mark.parametrize("q_gain", [1.0, 0.9])
def test_iq_quadrature_phase_and_gain(theta, q_gain):
    out = iq_field(1.0, arcsin_predistortion(np.array([0.0]), 5.0, 1.0),
                   arcsin_predistortion(np.array([1.0]), 5.0, 1.0), 5.0, 5.0, theta, q_gain=q_gain)
    assert out[0] == pytest.approx(0.5 * q_gain * np.exp(1j * theta), abs=1e-12)

@pytest.mark.parametrize("vpi", VPI)
def test_iq_field_is_passive(vpi):
    v = np.linspace(-2 * vpi, 2 * vpi, 41)
    vi, vq = np.meshgrid(v, v)
    out = iq_field(1.0, vi, vq, vpi, vpi, np.pi / 2)
    assert np.max(np.abs(out)**2) <= 1.0 + 1e-12



def numpy_iq_field(field, v_i, v_q, vpi, v_bias, quadrature_phase, a1=0.5, a2=0.5, q_gain=1.0):
    t_i = mzm_field(1.0, *push_pull(v_i, v_bias), vpi, a1, a2)
    t_q = mzm_field(1.0, *push_pull(v_q, v_bias), vpi, a1, a2)
    return 0.5 * field * (t_i + q_gain * np.exp(1j * quadrature_phase) * t_q)


@pytest.mark.parametrize("vpi, v_bias", [(1.0, 1.0), (2.5, 2.5), (5.0, 3.0)])
@pytest.mark.parametrize("a1, a2", [(0.5, 0.5), (0.52, 0.47)])
@pytest.mark.parametrize("theta, q_gain", [(np.pi / 2, 1.0), (np.pi / 2 - 0.09, 1.05)])
@pytest.mark.parametrize("n", [1, 1000, 2**14])
@pytest.mark.parametrize("seed", [0, 1])
def test_iq_field_matches_the_numpy_formula(vpi, v_bias, a1, a2, theta, q_gain, n, seed):
    rng = np.random.default_rng(seed)
    field = np.exp(1j * rng.uniform(0, 2 * np.pi, n)) * rng.uniform(0.01, 0.1, n)
    v_i, v_q = rng.uniform(-vpi, vpi, n), rng.uniform(-vpi, vpi, n)
    got = iq_field(field, v_i, v_q, vpi, v_bias, theta, a1, a2, q_gain)
    assert got.shape == (n,)
    assert got.dtype == np.complex128
    assert got == pytest.approx(numpy_iq_field(field, v_i, v_q, vpi, v_bias, theta, a1, a2,
                                               q_gain), abs=1e-15)


@pytest.mark.parametrize("field, v_i, v_q", [
    (1.0, 0.3, -0.2),
    (1.0, np.array([0.1, 0.4]), np.array([0.0, -0.3])),
    (np.array([1.0, 0.5j]), 0.2, np.array([0.1, 0.0])),
    (np.ones((2, 3)), np.linspace(-1, 1, 3), 0.25),
])
@pytest.mark.parametrize("vpi", VPI)
def test_iq_field_broadcasts_like_numpy(field, v_i, v_q, vpi):
    got = iq_field(field, v_i, v_q, vpi, vpi, np.pi / 2)
    expected = numpy_iq_field(field, v_i, v_q, vpi, vpi, np.pi / 2)
    assert np.shape(got) == np.shape(expected)
    assert got == pytest.approx(expected, abs=1e-15)
