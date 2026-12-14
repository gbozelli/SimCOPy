import numpy as np
import pytest
from simcopy.core.units import beta2_from_dispersion, db_per_m_to_np_per_m, effective_length
from simcopy.kernels.ssfm import propagate, FiberKernelParams, _linear_half

ALPHA = db_per_m_to_np_per_m(0.2e-3)
B2 = beta2_from_dispersion(16e-6, 1550e-9)
GAMMA = 1.3e-3
D_P = 0.1e-12 / np.sqrt(1e3)
L_C = 50.0


def gaussian(t, T0, P0=1.0, C=0.0):
    return np.sqrt(P0) * np.exp(-(1 + 1j * C) * t**2 / (2 * T0**2))


def fwhm(t, intensity):
    half = intensity.max() / 2
    above = np.where(intensity >= half)[0]
    i0, i1 = above[0], above[-1]
    tl = np.interp(half, [intensity[i0 - 1], intensity[i0]], [t[i0 - 1], t[i0]])
    tr = np.interp(half, [intensity[i1 + 1], intensity[i1]], [t[i1 + 1], t[i1]])
    return tr - tl


def jones_dgd(propagate_fn, n_real, df=1.25e9, n=64):
    out = []
    for r in range(n_real):
        J = np.empty((n, 2, 2), dtype=complex)
        for k in range(2):
            A = np.zeros((2, n), dtype=complex)
            A[k, 0] = 1.0
            o = propagate_fn(A, r)
            J[:, :, k] = np.fft.fft(o, axis=1).T
        ev = np.linalg.eigvals(np.linalg.solve(J[0], J[1]))
        out.append(abs(np.angle(ev[0] / ev[1])) / (2 * np.pi * df))
    return np.array(out)


def _axes(n, fs):
    return (np.arange(n) - n // 2) / fs, 2 * np.pi * np.fft.fftfreq(n, 1 / fs)

def _field(n_pol, n, seed):
    rng = np.random.default_rng(seed)
    return rng.standard_normal((n_pol, n)) + 1j * rng.standard_normal((n_pol, n))

def _energy(a):
    return np.sum(np.abs(a)**2)

def _nl_phase(inp, out, threshold=1e-6):
    i0 = np.abs(inp)**2
    m = i0 > threshold * i0.max()
    phi = np.zeros_like(i0)
    phi[m] = np.unwrap(np.angle(out[m] * np.conj(inp[m])))
    return phi

def _dgd(length, n_real, max_step):
    df, n = 1.25e9, 64
    omega = 2 * np.pi * np.fft.fftfreq(n, 1 / (n * df))
    def run(a, r):
        return propagate(a, omega, FiberKernelParams(length, 0.0, 0.0, 0.0, D_P, L_C),
                         rng=np.random.default_rng(10_000 + r), max_step=max_step)
    return jones_dgd(run, n_real, df, n)

@pytest.mark.parametrize("beta2, beta3, dz", [
    (B2, 0.0, 1e3), (B2, 8e-38, 5e3), (-B2, -8e-38, 80e3), (0.0, 8e-38, 1e3),
])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_linear_half_conserves_energy_without_loss(beta2, beta3, dz, n_pol):
    _, omega = _axes(256, 1e12)
    a = _field(n_pol, 256, 0)
    ax, ay = _linear_half(a[0], a[1] if n_pol == 2 else None, omega, beta2, 0.0, dz,
                          beta3=beta3)
    out = ax if ay is None else np.vstack([ax, ay])
    assert _energy(out) == pytest.approx(_energy(a), abs=0, rel=1e-12)

@pytest.mark.parametrize("alpha_db_km, dz", [(0.2, 1e3), (0.2, 80e3), (0.5, 10e3), (0.0, 5e3)])
@pytest.mark.parametrize("beta2", [0.0, B2])
def test_linear_half_applies_half_the_loss(alpha_db_km, dz, beta2):
    _, omega = _axes(256, 1e12)
    alpha = db_per_m_to_np_per_m(alpha_db_km * 1e-3)
    a = _field(1, 256, 1)[0]
    out, _ = _linear_half(a, None, omega, beta2, alpha, dz)
    assert _energy(out) == pytest.approx(_energy(a) * np.exp(-alpha * dz / 2), abs=0,
                                         rel=1e-12)

@pytest.mark.parametrize("beta2, beta3, alpha, dz", [
    (B2, 0.0, 0.0, 1e3), (B2, 8e-38, ALPHA, 5e3), (-B2, -8e-38, ALPHA, 20e3),
])
def test_two_half_steps_equal_one_step(beta2, beta3, alpha, dz):
    _, omega = _axes(256, 1e12)
    a = _field(1, 256, 2)[0]
    once, _ = _linear_half(a, None, omega, beta2, alpha, 2 * dz, beta3=beta3)
    half, _ = _linear_half(a, None, omega, beta2, alpha, dz, beta3=beta3)
    twice, _ = _linear_half(half, None, omega, beta2, alpha, dz, beta3=beta3)
    assert twice == pytest.approx(once, abs=1e-12)

@pytest.mark.parametrize("length", [1e3, 25e3, 80e3, 150e3])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_power_decays_exponentially(length, n_pol):
    _, omega = _axes(256, 1e12)
    a = np.ones((n_pol, 256), dtype=complex)
    out = propagate(a, omega, FiberKernelParams(length, 0.0, 0.0, ALPHA))
    assert np.mean(np.abs(out)**2) == pytest.approx(np.exp(-ALPHA * length), abs=0, rel=1e-12)

@pytest.mark.parametrize("length, loss_db", [(125e3, 25.0), (50e3, 10.0), (80e3, 16.0)])
def test_loss_in_db_is_linear_in_length(length, loss_db):
    _, omega = _axes(64, 1e12)
    out = propagate(np.ones((1, 64), dtype=complex), omega,
                    FiberKernelParams(length, 0.0, 0.0, ALPHA))
    assert -10 * np.log10(np.mean(np.abs(out)**2)) == pytest.approx(loss_db, abs=1e-9)

@pytest.mark.parametrize("length, step", [(1234.0, 500.0), (99.0, 500.0), (150e3, 7e3)])
def test_last_step_does_not_overshoot(length, step):
    _, omega = _axes(64, 1e12)
    out = propagate(np.ones((1, 64), dtype=complex), omega,
                    FiberKernelParams(length, 0.0, 0.0, ALPHA), max_step=step, min_step=step)
    assert np.mean(np.abs(out)**2) == pytest.approx(np.exp(-ALPHA * length), abs=0, rel=1e-12)

T_D, OMEGA_D = _axes(1 << 14, 1e12)
T0_D = 20e-12
LD = T0_D**2 / abs(B2)

def _fwhm_after(C, z):
    a = gaussian(T_D, T0_D, C=C)[None, :]
    out = propagate(a, OMEGA_D, FiberKernelParams(z, B2, 0.0, 0.0), max_step=z / 200)
    return fwhm(T_D, np.abs(out[0])**2)

def _broadening(C, z):
    return np.sqrt((1 + C * B2 * z / T0_D**2)**2 + (B2 * z / T0_D**2)**2)

@pytest.mark.parametrize("z_LD", [0.5, 1.0, 2.0, 4.0])
def test_gaussian_broadening_without_chirp(z_LD):
    z = z_LD * LD
    expected = fwhm(T_D, np.abs(gaussian(T_D, T0_D))**2) * np.sqrt(1 + z_LD**2)
    assert _fwhm_after(0.0, z) == pytest.approx(expected, rel=2e-3)

@pytest.mark.parametrize("C", [-2.0, 2.0])
@pytest.mark.parametrize("z_LD", [0.25, 0.5, 1.0])
def test_gaussian_broadening_with_chirp(C, z_LD):
    z = z_LD * LD
    expected = fwhm(T_D, np.abs(gaussian(T_D, T0_D))**2) * _broadening(C, z)
    assert _fwhm_after(C, z) == pytest.approx(expected, rel=2e-3)

@pytest.mark.parametrize("C, z_LD, narrower", [
    (2.0, 0.25, True), (1.0, 0.25, True), (2.0, 0.5, True), (-2.0, 0.25, False),
    (-1.0, 0.5, False),
])
def test_chirped_pulse_first_compresses_when_c_beta2_negative(C, z_LD, narrower):
    width_in = fwhm(T_D, np.abs(gaussian(T_D, T0_D))**2)
    assert (_fwhm_after(C, z_LD * LD) < width_in) == narrower

@pytest.mark.parametrize("beta3, T0", [
    (8e-38, 5e-12), (-8e-38, 5e-12), (8e-38, 8e-12), (-8e-38, 8e-12),
])
def test_beta3_oscillations_on_trailing_edge_when_positive(beta3, T0):
    t, omega = _axes(1 << 14, 1e12)
    ld3 = T0**3 / abs(beta3)
    a = gaussian(t, T0)[None, :]
    out = propagate(a, omega, FiberKernelParams(5 * ld3, 0.0, 0.0, 0.0, beta3=beta3),
                    max_step=ld3 / 20)
    i = np.abs(out[0])**2
    late, early = i[t > 3 * T0].sum(), i[t < -3 * T0].sum()
    assert (late > 10 * early) if beta3 > 0 else (early > 10 * late)

T_N, OMEGA_N = _axes(4096, 1e12)
T0_N = 20e-12

@pytest.mark.parametrize("length", [10e3, 50e3])
@pytest.mark.parametrize("phi_max", [0.5, 2.0])
def test_spm_keeps_pulse_shape(length, phi_max):
    p0 = phi_max / (GAMMA * effective_length(length, 0.2e-3))
    a = gaussian(T_N, T0_N, p0)[None, :]
    out = propagate(a, OMEGA_N, FiberKernelParams(length, 0.0, GAMMA, ALPHA, manakov=False))
    i0, i1 = np.abs(a[0])**2, np.abs(out[0])**2
    assert i1 / i1.max() == pytest.approx(i0 / i0.max(), abs=1e-9)

@pytest.mark.parametrize("length", [10e3, 50e3])
@pytest.mark.parametrize("phi_max", [0.5, 2.0])
def test_spm_phase_has_pulse_shape(length, phi_max):
    p0 = phi_max / (GAMMA * effective_length(length, 0.2e-3))
    a = gaussian(T_N, T0_N, p0)[None, :]
    out = propagate(a, OMEGA_N, FiberKernelParams(length, 0.0, GAMMA, ALPHA, manakov=False))
    phi, i0 = _nl_phase(a[0], out[0]), np.abs(a[0])**2
    window = i0 > 1e-3 * i0.max()
    assert np.argmax(phi) == np.argmax(i0)
    assert phi[window] / phi.max() == pytest.approx(i0[window] / i0.max(), abs=2e-4)

@pytest.mark.parametrize("manakov, factor", [(False, 1.0), (True, 8.0 / 9.0)])
@pytest.mark.parametrize("length", [10e3, 50e3, 125e3])
@pytest.mark.parametrize("p0", [1e-2, 0.1])
def test_spm_max_phase(manakov, factor, length, p0):
    leff = effective_length(length, 0.2e-3)
    if manakov:
        a = np.vstack([gaussian(T_N, T0_N, p0 / 2), gaussian(T_N, T0_N, p0 / 2)])
    else:
        a = gaussian(T_N, T0_N, p0)[None, :]
    out = propagate(a, OMEGA_N, FiberKernelParams(length, 0.0, GAMMA, ALPHA, manakov=manakov))
    assert _nl_phase(a[0], out[0]).max() == \
        pytest.approx(factor * GAMMA * p0 * leff, abs=0, rel=1e-9)

T0_S = 10e-12
T_S, OMEGA_S = _axes(2048, 2048 / (80 * T0_S))
LD_S = T0_S**2 / abs(B2)
P0_S = abs(B2) / (GAMMA * T0_S**2)
Z0_S = np.pi / 2 * LD_S
A0_S = (np.sqrt(P0_S) / np.cosh(T_S / T0_S)).astype(complex)[None, :]

def _soliton_error(z, step=None):
    kw = {} if step is None else dict(max_step=step, max_phase_deg=1e9, min_step=step)
    out = propagate(A0_S, OMEGA_S, FiberKernelParams(z, B2, GAMMA, 0.0, manakov=False), **kw)
    i0, i1 = np.abs(A0_S[0])**2, np.abs(out[0])**2
    return np.max(np.abs(i1 - i0)) / i0.max()

@pytest.mark.parametrize("periods", [1, 2, 4])
def test_soliton_keeps_shape(periods):
    assert _soliton_error(periods * Z0_S) < 1e-3

@pytest.mark.parametrize("periods", [1, 2])
@pytest.mark.parametrize("step_LD", [1 / 10, 1 / 20])
def test_ssfm_is_second_order(periods, step_LD):
    z = periods * Z0_S
    order = np.log2(_soliton_error(z, step_LD * LD_S) / _soliton_error(z, step_LD * LD_S / 2))
    assert order > 1.7

@pytest.mark.parametrize("length", [2e3, 10e3, 40e3])
def test_dgd_rms_follows_sqrt_length(length):
    tau = _dgd(length, 200, max_step=1e3)
    assert np.sqrt(np.mean(tau**2)) == pytest.approx(D_P * np.sqrt(length), abs=0, rel=0.10)

@pytest.mark.parametrize("step", [1000.0, 50.0, 5.0])
def test_dgd_does_not_depend_on_step(step):
    tau = _dgd(2e3, 200, max_step=step)
    assert np.sqrt(np.mean(tau**2)) == pytest.approx(D_P * np.sqrt(2e3), abs=0, rel=0.10)

@pytest.mark.parametrize("length", [10e3, 20e3])
def test_dgd_is_maxwellian(length):
    tau = _dgd(length, 400, max_step=1e3)
    assert np.mean(tau) / np.sqrt(np.mean(tau**2)) == \
        pytest.approx(np.sqrt(8 / (3 * np.pi)), abs=0.03)

@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("positions", [[0.0, 40e3, 80e3], [0.0, 80e3], [10e3, 30e3, 80e3]])
def test_positions_first_and_last(n_pol, positions):
    _, omega = _axes(256, 1e12)
    a = _field(n_pol, 256, 3) * 1e-2
    p = FiberKernelParams(80e3, B2, GAMMA, ALPHA)
    out, snaps = propagate(a, omega, p, positions=positions)
    assert len(snaps) == len(positions)
    assert snaps[-1] == pytest.approx(out, abs=0)
    if positions[0] == 0.0:
        assert snaps[0] == pytest.approx(a, abs=0)

@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("positions", [[20e3, 50e3, 80e3], [7e3, 33e3]])
def test_positions_match_shorter_fibers_without_nonlinearity(n_pol, positions):
    _, omega = _axes(256, 1e12)
    a = _field(n_pol, 256, 4)
    _, snaps = propagate(a, omega, FiberKernelParams(80e3, B2, 0.0, ALPHA),
                         positions=positions)
    for z, snap in zip(positions, snaps):
        alone = propagate(a, omega, FiberKernelParams(z, B2, 0.0, ALPHA))
        assert snap == pytest.approx(alone, abs=1e-12)

@pytest.mark.parametrize("positions", [[50e3, 20e3], [-1.0, 10e3], [10e3, 81e3]])
def test_positions_refuse_invalid(positions):
    _, omega = _axes(64, 1e12)
    with pytest.raises(ValueError, match="positions"):
        propagate(np.ones((1, 64), dtype=complex), omega,
                  FiberKernelParams(80e3, B2, 0.0, ALPHA), positions=positions)

@pytest.mark.parametrize("length, gamma", [(10e3, GAMMA), (80e3, GAMMA), (80e3, 0.0)])
@pytest.mark.parametrize("seed", [0, 1])
def test_vector_without_y_matches_scalar(length, gamma, seed):
    _, omega = _axes(256, 1e12)
    a = _field(1, 256, seed) * 3e-2
    p = FiberKernelParams(length, B2, gamma, ALPHA, manakov=False)
    scalar = propagate(a, omega, p)
    vector = propagate(np.vstack([a[0], np.zeros(256)]), omega, p)
    assert vector[0] == pytest.approx(scalar[0], abs=1e-12)
    assert vector[1] == pytest.approx(np.zeros(256), abs=1e-12)

@pytest.mark.xfail(strict=True, reason="revisao.md, item 30: gira com pmd_coefficient = 0")
@pytest.mark.parametrize("seed", [0, 1])
def test_zero_pmd_ignores_rng(seed):
    _, omega = _axes(256, 1e12)
    a = _field(2, 256, seed)
    p = FiberKernelParams(10e3, B2, 0.0, ALPHA, pmd_coefficient=0.0)
    with_rng = propagate(a, omega, p, rng=np.random.default_rng(seed))
    assert with_rng == pytest.approx(propagate(a, omega, p), abs=1e-12)
