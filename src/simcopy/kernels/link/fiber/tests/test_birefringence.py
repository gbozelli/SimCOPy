import numpy as np
import pytest
from simcopy.kernels.link.fiber.birefringence import (random_su2, sections_crossed, dgd_for_step,
                                                      apply_dgd_freq, apply_rotation)

I2 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)


class _FixedNormal:
    def __init__(self, g):
        self.g = np.asarray(g, dtype=float)

    def standard_normal(self, n):
        return self.g.copy()

def _many(seed, n=20000):
    rng = np.random.default_rng(seed)
    return np.array([random_su2(rng) for _ in range(n)])

def _stokes_from_x(U):
    ax, ay = U[:, 0, 0], U[:, 1, 0]
    return np.stack([abs(ax)**2 - abs(ay)**2, 2 * np.real(ax * np.conj(ay)),
                     2 * np.imag(ax * np.conj(ay))], axis=1)

def _signal(n, seed):
    rng = np.random.default_rng(seed)
    return rng.standard_normal(n) + 1j * rng.standard_normal(n)

@pytest.mark.parametrize("g, expected", [
    ([1, 0, 0, 0], I2),
    ([3, 0, 0, 0], I2),
    ([0, 1, 0, 0], -1j * SX),
    ([0, 0, 1, 0], -1j * SY),
    ([0, 0, 0, 2], -1j * SZ),
    ([0, 0, 0, -1], 1j * SZ),
    ([1, 1, 0, 0], (I2 - 1j * SX) / np.sqrt(2)),
    ([1, 2, 2, 4], (I2 - 1j * (2 * SX + 2 * SY + 4 * SZ)) / 5),
    ([-1, 0, 0, 0], -I2),
    ([-2, 0, 0, 0], -I2),
])
def test_random_su2_formula(g, expected):
    assert random_su2(_FixedNormal(g)) == pytest.approx(expected, abs=1e-15)

@pytest.mark.parametrize("seed", [0, 1, 7, 12345])
def test_random_su2_is_special_unitary(seed):
    U = random_su2(np.random.default_rng(seed))
    assert U @ U.conj().T == pytest.approx(I2, abs=1e-14)
    assert np.linalg.det(U) == pytest.approx(1.0, abs=1e-14)
    assert U[1, 1] == pytest.approx(np.conj(U[0, 0]), abs=1e-15)
    assert U[1, 0] == pytest.approx(-np.conj(U[0, 1]), abs=1e-15)

@pytest.mark.parametrize("seed", [0, 1, 7, 12345])
def test_random_su2_same_seed_same_matrix(seed):
    U1 = random_su2(np.random.default_rng(seed))
    U2 = random_su2(np.random.default_rng(seed))
    U3 = random_su2(np.random.default_rng(seed + 1))
    assert np.array_equal(U1, U2)
    assert not np.allclose(U1, U3)

@pytest.mark.parametrize("seed", [0, 3])
def test_random_su2_is_haar(seed):
    U = _many(seed)
    h = np.histogram(np.abs(U[:, 0, 0])**2, bins=10, range=(0, 1))[0] / (len(U) / 10)
    assert np.abs(h - 1).max() < 0.08
    assert np.abs(U.mean(axis=0)).max() < 0.02

@pytest.mark.parametrize("seed", [0, 3])
@pytest.mark.parametrize("k", [0, 1, 2])
def test_random_su2_covers_poincare_sphere(seed, k):
    S = _stokes_from_x(_many(seed))
    h = np.histogram(S[:, k], bins=8, range=(-1, 1))[0] / (len(S) / 8)
    assert np.abs(h - 1).max() < 0.06
    assert np.mean(S[:, k] > 0) == pytest.approx(0.5, abs=0.03)

@pytest.mark.parametrize("z0, z1, correlation_length, n", [
    (10.0, 49.0, 50.0, 0),
    (100.0, 100.5, 50.0, 0),
    (10.0, 50.0, 50.0, 1),
    (50.0, 100.0, 50.0, 1),
    (49.0, 51.0, 50.0, 1),
    (25.0, 175.0, 50.0, 3),
    (0.0, 49.0, 50.0, 1),
    (0.0, 50.0, 50.0, 2),
    (0.0, 5000.0, 50.0, 101),
    (0.0, 10.0, 0.0, 1),
    (30.0, 40.0, -1.0, 1),
])
def test_sections_crossed(z0, z1, correlation_length, n):
    assert sections_crossed(z0, z1, correlation_length) == n

@pytest.mark.parametrize("pmd_coefficient, step, correlation_length, dgd", [
    (1e-15, 1.0, 100.0, 1e-16),
    (1e-15, 25.0, 100.0, 2.5e-15),
    (1e-15, 100.0, 100.0, 1e-14),
    (1e-15, 400.0, 100.0, 2e-14),
    (1e-15, 1e4, 100.0, 1e-13),
    (3e-15, 1e4, 100.0, 3e-13),
    (0.0, 400.0, 100.0, 0.0),
])
def test_dgd_for_step(pmd_coefficient, step, correlation_length, dgd):
    assert dgd_for_step(pmd_coefficient, step, correlation_length) == \
        pytest.approx(dgd, abs=0, rel=1e-12)

@pytest.mark.parametrize("pmd_coefficient, correlation_length", [
    (1e-15, 50.0), (1e-15, 100.0), (3.16e-15, 50.0),
])
def test_dgd_for_step_is_continuous_at_correlation_length(pmd_coefficient,
                                                          correlation_length):
    below = dgd_for_step(pmd_coefficient, correlation_length * (1 - 1e-9), correlation_length)
    above = dgd_for_step(pmd_coefficient, correlation_length * (1 + 1e-9), correlation_length)
    assert below == pytest.approx(above, abs=0, rel=1e-8)

@pytest.mark.parametrize("n", [1, 2, 5, 10])
@pytest.mark.parametrize("correlation_length", [50.0, 100.0])
def test_dgd_adds_linearly_inside_a_section(n, correlation_length):
    D = 3.16e-15
    parts = n * dgd_for_step(D, correlation_length / n, correlation_length)
    assert parts == pytest.approx(dgd_for_step(D, correlation_length, correlation_length),
                                  abs=0, rel=1e-12)

@pytest.mark.parametrize("n, step", [(1, 50.0), (4, 50.0), (10, 200.0), (100, 5e3)])
@pytest.mark.parametrize("correlation_length", [50.0])
def test_dgd_adds_in_quadrature_across_sections(n, step, correlation_length):
    D = 3.16e-15
    parts = np.sqrt(n) * dgd_for_step(D, step, correlation_length)
    assert parts == pytest.approx(dgd_for_step(D, n * step, correlation_length),
                                  abs=0, rel=1e-12)

@pytest.mark.parametrize("n, k, seed", [(64, 1, 0), (64, 3, 1), (128, 10, 2), (63, 2, 3)])
def test_dgd_delays_x_and_advances_y(n, k, seed):
    dt = 1e-12
    omega = 2 * np.pi * np.fft.fftfreq(n, dt)
    x = _signal(n, seed)
    X, Y = apply_dgd_freq(np.fft.fft(x), np.fft.fft(x), omega, 2 * k * dt)
    assert np.fft.ifft(X) == pytest.approx(np.roll(x, k), abs=1e-13)
    assert np.fft.ifft(Y) == pytest.approx(np.roll(x, -k), abs=1e-13)

@pytest.mark.parametrize("n, seed", [(64, 0), (63, 1)])
def test_dgd_zero_returns_input(n, seed):
    X, Y = np.fft.fft(_signal(n, seed)), np.fft.fft(_signal(n, seed + 1))
    X2, Y2 = apply_dgd_freq(X, Y, 2 * np.pi * np.fft.fftfreq(n, 1e-12), 0.0)
    assert np.array_equal(X2, X) and np.array_equal(Y2, Y)

@pytest.mark.parametrize("dtau", [0.3e-12, 3.7e-12, 10e-12, -5.2e-12])
@pytest.mark.parametrize("n", [1024, 2048])
def test_dgd_relative_delay_equals_dtau(dtau, n):
    dt, T0 = 1e-12, 20e-12
    t = (np.arange(n) - n // 2) * dt
    pulse = np.exp(-t**2 / (2 * T0**2)).astype(complex)
    X, Y = apply_dgd_freq(np.fft.fft(pulse), np.fft.fft(pulse),
                          2 * np.pi * np.fft.fftfreq(n, dt), dtau)
    centroid = [np.sum(t * np.abs(np.fft.ifft(F))**2) / np.sum(np.abs(np.fft.ifft(F))**2)
                for F in (X, Y)]
    assert centroid[0] == pytest.approx(dtau / 2, abs=1e-18)
    assert centroid[0] - centroid[1] == pytest.approx(dtau, abs=1e-18)

@pytest.mark.parametrize("dtau", [0.3e-12, 3.7e-12, -5.2e-12])
@pytest.mark.parametrize("seed", [0, 1])
def test_dgd_conserves_energy(dtau, seed):
    X, Y = np.fft.fft(_signal(64, seed)), np.fft.fft(_signal(64, seed + 1))
    X2, Y2 = apply_dgd_freq(X, Y, 2 * np.pi * np.fft.fftfreq(64, 1e-12), dtau)
    assert np.sum(abs(X2)**2 + abs(Y2)**2) == \
        pytest.approx(np.sum(abs(X)**2 + abs(Y)**2), abs=0, rel=1e-12)

@pytest.mark.parametrize("n, seed", [(64, 0), (63, 1)])
def test_rotation_identity(n, seed):
    ax, ay = _signal(n, seed), _signal(n, seed + 1)
    bx, by = apply_rotation(ax, ay, I2)
    assert np.array_equal(bx, ax) and np.array_equal(by, ay)

@pytest.mark.parametrize("n, seed", [(64, 0), (63, 1)])
def test_rotation_swaps_axes(n, seed):
    ax, ay = _signal(n, seed), _signal(n, seed + 1)
    bx, by = apply_rotation(ax, ay, -1j * SX)
    assert bx == pytest.approx(-1j * ay, abs=1e-15)
    assert by == pytest.approx(-1j * ax, abs=1e-15)

@pytest.mark.parametrize("seed", [0, 1, 7])
def test_rotation_conserves_energy_and_inverts(seed):
    U = random_su2(np.random.default_rng(seed))
    ax, ay = _signal(64, seed), _signal(64, seed + 1)
    bx, by = apply_rotation(ax, ay, U)
    assert np.sum(abs(bx)**2 + abs(by)**2) == \
        pytest.approx(np.sum(abs(ax)**2 + abs(ay)**2), abs=0, rel=1e-12)
    cx, cy = apply_rotation(bx, by, U.conj().T)
    assert cx == pytest.approx(ax, abs=1e-13)
    assert cy == pytest.approx(ay, abs=1e-13)

@pytest.mark.parametrize("a, b, seed", [(2.0, 0.0, 0), (1.0, -1.0, 1), (0.5j, 3.0, 2)])
def test_rotation_is_linear(a, b, seed):
    U = random_su2(np.random.default_rng(seed))
    x1, y1, x2, y2 = (_signal(64, seed + k) for k in range(4))
    bx, by = apply_rotation(a * x1 + b * x2, a * y1 + b * y2, U)
    r1, r2 = apply_rotation(x1, y1, U), apply_rotation(x2, y2, U)
    assert bx == pytest.approx(a * r1[0] + b * r2[0], abs=1e-13)
    assert by == pytest.approx(a * r1[1] + b * r2[1], abs=1e-13)
