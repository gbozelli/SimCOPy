import numpy as np
import pytest
from simcopy.core.device import gpu_available
from simcopy.core.units import beta2_from_dispersion, db_per_m_to_np_per_m, effective_length
from simcopy.kernels.link.fiber.ssfm import (propagate, FiberKernelParams, linear_operator,
                                             quantized_step, STEP_RATIO)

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
                         rng=np.random.default_rng(10_000 + r), max_step=max_step, max_phase_deg=0.5)
    return jones_dgd(run, n_real, df, n)

def _linear(a, omega, beta2, alpha, dz, beta3=0.0):
    op = linear_operator(omega, FiberKernelParams(1.0, beta2, 0.0, alpha, beta3=beta3), dz)
    return np.fft.ifft(np.fft.fft(a, axis=-1) * op, axis=-1)

@pytest.mark.parametrize("beta2, beta3, dz", [
    (B2, 0.0, 1e3), (B2, 8e-38, 5e3), (-B2, -8e-38, 80e3), (0.0, 8e-38, 1e3),
])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_linear_operator_conserves_energy_without_loss(beta2, beta3, dz, n_pol):
    _, omega = _axes(256, 1e12)
    a = _field(n_pol, 256, 0)
    out = _linear(a, omega, beta2, 0.0, dz, beta3)
    assert _energy(out) == pytest.approx(_energy(a), abs=0, rel=1e-12)

@pytest.mark.parametrize("alpha_db_km, dz", [(0.2, 1e3), (0.2, 80e3), (0.5, 10e3), (0.0, 5e3)])
@pytest.mark.parametrize("beta2", [0.0, B2])
def test_linear_operator_applies_the_loss(alpha_db_km, dz, beta2):
    _, omega = _axes(256, 1e12)
    alpha = db_per_m_to_np_per_m(alpha_db_km * 1e-3)
    a = _field(1, 256, 1)
    out = _linear(a, omega, beta2, alpha, dz)
    assert _energy(out) == pytest.approx(_energy(a) * np.exp(-alpha * dz), abs=0, rel=1e-12)

@pytest.mark.parametrize("beta2, beta3, alpha, dz", [
    (B2, 0.0, 0.0, 1e3), (B2, 8e-38, ALPHA, 5e3), (-B2, -8e-38, ALPHA, 20e3),
])
def test_two_half_steps_equal_one_step(beta2, beta3, alpha, dz):
    _, omega = _axes(256, 1e12)
    a = _field(1, 256, 2)
    once = _linear(a, omega, beta2, alpha, 2 * dz, beta3)
    twice = _linear(_linear(a, omega, beta2, alpha, dz, beta3), omega, beta2, alpha, dz, beta3)
    assert twice == pytest.approx(once, abs=1e-12)

@pytest.mark.parametrize("max_step", [5e3, 1e3, 7.0])
@pytest.mark.parametrize("fraction", [1.0, 0.999, 0.5, 0.3, 1e-3])
def test_quantized_step_is_the_largest_step_of_the_scale_below(max_step, fraction):
    dz = quantized_step(fraction * max_step, max_step)
    k = np.log(max_step / dz) / np.log(STEP_RATIO)
    assert k == pytest.approx(round(k), abs=1e-9)
    assert dz <= fraction * max_step * (1 + 1e-12)
    assert dz * STEP_RATIO > fraction * max_step

@pytest.mark.parametrize("max_step", [5e3, 1e3])
@pytest.mark.parametrize("dz", [1.0, 2.0, 1e9])
def test_quantized_step_never_exceeds_max_step(max_step, dz):
    assert quantized_step(dz * max_step, max_step) == pytest.approx(min(dz, 1.0) * max_step,
                                                                    abs=0, rel=1e-12)

@pytest.mark.parametrize("length", [1e3, 25e3, 80e3, 150e3])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_power_decays_exponentially(length, n_pol):
    _, omega = _axes(256, 1e12)
    a = np.ones((n_pol, 256), dtype=complex)
    out = propagate(a, omega, FiberKernelParams(length, 0.0, 0.0, ALPHA), max_step=5e3, max_phase_deg=0.5)
    assert np.mean(np.abs(out)**2) == pytest.approx(np.exp(-ALPHA * length), abs=0, rel=1e-12)

@pytest.mark.parametrize("length, loss_db", [(125e3, 25.0), (50e3, 10.0), (80e3, 16.0)])
def test_loss_in_db_is_linear_in_length(length, loss_db):
    _, omega = _axes(64, 1e12)
    out = propagate(np.ones((1, 64), dtype=complex), omega,
                    FiberKernelParams(length, 0.0, 0.0, ALPHA), max_step=5e3, max_phase_deg=0.5)
    assert -10 * np.log10(np.mean(np.abs(out)**2)) == pytest.approx(loss_db, abs=1e-9)

@pytest.mark.parametrize("length, step", [(1234.0, 500.0), (99.0, 500.0), (150e3, 7e3)])
def test_last_step_does_not_overshoot(length, step):
    _, omega = _axes(64, 1e12)
    out = propagate(np.ones((1, 64), dtype=complex), omega,
                    FiberKernelParams(length, 0.0, 0.0, ALPHA), max_step=step, min_step=step, max_phase_deg=0.5)
    assert np.mean(np.abs(out)**2) == pytest.approx(np.exp(-ALPHA * length), abs=0, rel=1e-12)

T_D, OMEGA_D = _axes(1 << 14, 1e12)
T0_D = 20e-12
LD = T0_D**2 / abs(B2)

def _fwhm_after(C, z):
    a = gaussian(T_D, T0_D, C=C)[None, :]
    out = propagate(a, OMEGA_D, FiberKernelParams(z, B2, 0.0, 0.0), max_step=z / 200, max_phase_deg=0.5)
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
                    max_step=ld3 / 20, max_phase_deg=0.5)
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
    out = propagate(a, OMEGA_N, FiberKernelParams(length, 0.0, GAMMA, ALPHA, manakov=False), max_step=5e3, max_phase_deg=0.5)
    i0, i1 = np.abs(a[0])**2, np.abs(out[0])**2
    assert i1 / i1.max() == pytest.approx(i0 / i0.max(), abs=1e-9)

@pytest.mark.parametrize("length", [10e3, 50e3])
@pytest.mark.parametrize("phi_max", [0.5, 2.0])
def test_spm_phase_has_pulse_shape(length, phi_max):
    p0 = phi_max / (GAMMA * effective_length(length, 0.2e-3))
    a = gaussian(T_N, T0_N, p0)[None, :]
    out = propagate(a, OMEGA_N, FiberKernelParams(length, 0.0, GAMMA, ALPHA, manakov=False), max_step=5e3, max_phase_deg=0.5)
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
    out = propagate(a, OMEGA_N, FiberKernelParams(length, 0.0, GAMMA, ALPHA, manakov=manakov), max_step=5e3, max_phase_deg=0.5)
    assert _nl_phase(a[0], out[0]).max() == \
        pytest.approx(factor * GAMMA * p0 * leff, abs=0, rel=1e-9)

T0_S = 10e-12
T_S, OMEGA_S = _axes(2048, 2048 / (80 * T0_S))
LD_S = T0_S**2 / abs(B2)
P0_S = abs(B2) / (GAMMA * T0_S**2)
Z0_S = np.pi / 2 * LD_S
A0_S = (np.sqrt(P0_S) / np.cosh(T_S / T0_S)).astype(complex)[None, :]

def _soliton_error(z, step=None):
    kw = {"max_step": 5e3, "max_phase_deg": 0.5} if step is None else \
        {"max_step": step, "max_phase_deg": 1e9, "min_step": step}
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

@pytest.mark.parametrize("length", [10e3, 20e3])
def test_coefficient_is_the_rms_dgd_convention(length):
    tau = _dgd(length, 400, max_step=1e3)
    assert np.mean(tau) == pytest.approx(np.sqrt(8 / (3 * np.pi)) * D_P * np.sqrt(length),
                                         abs=0, rel=0.08)
    assert np.sqrt(np.mean(tau**2)) == pytest.approx(D_P * np.sqrt(length), abs=0, rel=0.08)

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
    out, snaps = propagate(a, omega, p, positions=positions, max_step=5e3, max_phase_deg=0.5)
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
                         positions=positions, max_step=5e3, max_phase_deg=0.5)
    for z, snap in zip(positions, snaps):
        alone = propagate(a, omega, FiberKernelParams(z, B2, 0.0, ALPHA), max_step=5e3, max_phase_deg=0.5)
        assert snap == pytest.approx(alone, abs=1e-12)

@pytest.mark.parametrize("positions", [[50e3, 20e3], [-1.0, 10e3], [10e3, 81e3]])
def test_positions_refuse_invalid(positions):
    _, omega = _axes(64, 1e12)
    with pytest.raises(ValueError, match="positions"):
        propagate(np.ones((1, 64), dtype=complex), omega,
                  FiberKernelParams(80e3, B2, 0.0, ALPHA), positions=positions, max_step=5e3, max_phase_deg=0.5)

@pytest.mark.parametrize("length, gamma", [(10e3, GAMMA), (80e3, GAMMA), (80e3, 0.0)])
@pytest.mark.parametrize("seed", [0, 1])
def test_vector_without_y_matches_scalar(length, gamma, seed):
    _, omega = _axes(256, 1e12)
    a = _field(1, 256, seed) * 3e-2
    p = FiberKernelParams(length, B2, gamma, ALPHA, manakov=False)
    scalar = propagate(a, omega, p, max_step=5e3, max_phase_deg=0.5)
    vector = propagate(np.vstack([a[0], np.zeros(256)]), omega, p, max_step=5e3, max_phase_deg=0.5)
    assert vector[0] == pytest.approx(scalar[0], abs=1e-12)
    assert vector[1] == pytest.approx(np.zeros(256), abs=1e-12)

@pytest.mark.parametrize("seed", [0, 1])
def test_zero_pmd_ignores_rng(seed):
    _, omega = _axes(256, 1e12)
    a = _field(2, 256, seed)
    p = FiberKernelParams(10e3, B2, 0.0, ALPHA, pmd_coefficient=0.0)
    with_rng = propagate(a, omega, p, rng=np.random.default_rng(seed), max_step=5e3, max_phase_deg=0.5)
    assert with_rng == pytest.approx(propagate(a, omega, p, max_step=5e3, max_phase_deg=0.5), abs=1e-12)

def _plain_split_step(a, omega, p, step, rng):
    from simcopy.kernels.link.fiber import birefringence as bir
    a = a.astype(complex)
    vec = a.shape[0] == 2
    factor = 8.0 / 9.0 if p.manakov else 1.0
    z = 0.0
    while z < p.length - 1e-9:
        dz = min(step, p.length - z)
        half = linear_operator(omega, p, dz / 2)
        spectrum = np.fft.fft(a, axis=-1) * half
        if vec:
            ph = np.exp(-0.5j * omega * bir.dgd_for_step(p.pmd_coefficient, dz,
                                                          p.correlation_length))
            spectrum = spectrum * np.vstack([ph, np.conj(ph)])
        a = np.fft.ifft(spectrum, axis=-1)
        dz_nl = 2 * np.sinh(p.alpha_np * dz / 2) / p.alpha_np if p.alpha_np else dz
        a = a * np.exp(1j * p.gamma * factor * np.sum(np.abs(a)**2, axis=0) * dz_nl)
        a = np.fft.ifft(np.fft.fft(a, axis=-1) * half, axis=-1)
        if rng is not None and p.pmd_coefficient > 0 and \
                bir.sections_crossed(z, z + dz, p.correlation_length) > 0:
            a = np.vstack(bir.apply_rotation(a[0], a[1], bir.random_su2(rng)))
        z += dz
    return a

@pytest.mark.parametrize("n_pol, pmd", [(1, 0.0), (2, 0.0), (2, D_P)])
@pytest.mark.parametrize("length, step", [(10e3, 1e3), (25e3, 3e3), (7e3, 7e3)])
@pytest.mark.parametrize("seed", [0, 1])
def test_merged_half_steps_match_plain_split_step(n_pol, pmd, length, step, seed):
    _, omega = _axes(256, 1e12)
    a = _field(n_pol, 256, seed) * 3e-2
    p = FiberKernelParams(length, B2, GAMMA, ALPHA, pmd, 500.0, beta3=8e-38)
    rng = (lambda: np.random.default_rng(seed)) if pmd else (lambda: None)
    out = propagate(a, omega, p, rng=rng(), max_step=step, min_step=step, max_phase_deg=1e9)
    assert out == pytest.approx(_plain_split_step(a, omega, p, step, rng()), abs=1e-12)

def _soliton_error_local(z, tolerance):
    out = propagate(A0_S, OMEGA_S, FiberKernelParams(z, B2, GAMMA, 0.0, manakov=False),
                    max_step=z, local_error=tolerance, max_phase_deg=0.5)
    i0, i1 = np.abs(A0_S[0])**2, np.abs(out[0])**2
    return np.max(np.abs(i1 - i0)) / i0.max()

@pytest.mark.parametrize("periods", [1, 2, 4])
@pytest.mark.parametrize("tolerance", [1e-4, 1e-5])
def test_local_error_soliton_keeps_shape(periods, tolerance):
    assert _soliton_error_local(periods * Z0_S, tolerance) < 1e-3

@pytest.mark.parametrize("periods", [1, 2])
@pytest.mark.parametrize("loose, tight", [(1e-2, 1e-4), (1e-3, 1e-5)])
def test_local_error_tighter_tolerance_gives_smaller_error(periods, loose, tight):
    assert _soliton_error_local(periods * Z0_S, tight) < _soliton_error_local(periods * Z0_S, loose)

@pytest.mark.parametrize("length", [1e3, 25e3, 150e3])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("tolerance", [1e-3, 1e-6])
def test_local_error_power_decays_exponentially(length, n_pol, tolerance):
    _, omega = _axes(256, 1e12)
    a = np.ones((n_pol, 256), dtype=complex)
    out = propagate(a, omega, FiberKernelParams(length, B2, 0.0, ALPHA), local_error=tolerance, max_step=5e3, max_phase_deg=0.5)
    assert np.mean(np.abs(out)**2) == pytest.approx(np.exp(-ALPHA * length), abs=0, rel=1e-12)

@pytest.mark.parametrize("length, phi_max", [(10e3, 0.5), (50e3, 2.0)])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("tolerance", [1e-4, 1e-5])
def test_local_error_matches_fine_phase_criterion(length, phi_max, n_pol, tolerance):
    t, omega = _axes(1024, 2e12)
    p0 = phi_max / (GAMMA * 8 / 9 * effective_length(length, 0.2e-3))
    a = np.vstack([gaussian(t, 10e-12, p0 / n_pol)] * n_pol)
    p = FiberKernelParams(length, B2, GAMMA, ALPHA)
    reference = propagate(a, omega, p, max_step=50.0, max_phase_deg=0.01)
    out = propagate(a, omega, p, local_error=tolerance, max_step=5e3, max_phase_deg=0.5)
    assert np.linalg.norm(out - reference) / np.linalg.norm(reference) < 30 * tolerance

@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("positions", [[0.0, 40e3, 80e3], [10e3, 30e3, 80e3]])
def test_local_error_positions_first_and_last(n_pol, positions):
    _, omega = _axes(256, 1e12)
    a = _field(n_pol, 256, 3) * 1e-2
    out, snaps = propagate(a, omega, FiberKernelParams(80e3, B2, GAMMA, ALPHA),
                           positions=positions, local_error=1e-4, max_step=5e3, max_phase_deg=0.5)
    assert len(snaps) == len(positions)
    assert snaps[-1] == pytest.approx(out, abs=0)
    if positions[0] == 0.0:
        assert snaps[0] == pytest.approx(a, abs=0)

@pytest.mark.parametrize("positions", [[20e3, 50e3, 80e3], [7e3, 33e3]])
def test_local_error_positions_match_shorter_fibers_without_nonlinearity(positions):
    _, omega = _axes(256, 1e12)
    a = _field(2, 256, 4)
    _, snaps = propagate(a, omega, FiberKernelParams(80e3, B2, 0.0, ALPHA),
                         positions=positions, local_error=1e-4, max_step=5e3, max_phase_deg=0.5)
    for z, snap in zip(positions, snaps):
        alone = propagate(a, omega, FiberKernelParams(z, B2, 0.0, ALPHA), max_step=5e3, max_phase_deg=0.5)
        assert snap == pytest.approx(alone, abs=1e-12)

@pytest.mark.parametrize("length", [2e3, 10e3])
def test_local_error_dgd_rms_follows_sqrt_length(length):
    df, n = 1.25e9, 64
    omega = 2 * np.pi * np.fft.fftfreq(n, 1 / (n * df))
    def run(a, r):
        return propagate(a, omega, FiberKernelParams(length, 0.0, 0.0, 0.0, D_P, L_C),
                         rng=np.random.default_rng(10_000 + r), max_step=1e3, local_error=1e-4, max_phase_deg=0.5)
    tau = jones_dgd(run, 200, df, n)
    assert np.sqrt(np.mean(tau**2)) == pytest.approx(D_P * np.sqrt(length), abs=0, rel=0.10)

@pytest.mark.parametrize("tolerance", [0.0, -1e-4])
def test_local_error_refuses_non_positive_tolerance(tolerance):
    _, omega = _axes(64, 1e12)
    with pytest.raises(ValueError):
        propagate(np.ones((1, 64), dtype=complex), omega, FiberKernelParams(1e3, B2, 0.0, ALPHA),
                  local_error=tolerance, max_step=5e3, max_phase_deg=0.5)

@pytest.mark.parametrize("pmd", [1e-15, 3e-15])
@pytest.mark.parametrize("length", [1e3, 80e3])
def test_pmd_needs_correlation_length(pmd, length):
    with pytest.raises(ValueError, match="correlation_length"):
        FiberKernelParams(length, -2e-26, 1.3e-3, 0.0, pmd_coefficient=pmd)

@pytest.mark.parametrize("correlation_length", [None, 10.0, 50.0])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_without_pmd_correlation_length_changes_nothing(correlation_length, n_pol):
    rng = np.random.default_rng(4)
    field = rng.standard_normal((n_pol, 256)) + 1j * rng.standard_normal((n_pol, 256))
    omega = 2 * np.pi * np.fft.fftfreq(256, 1e-12)
    base = propagate(field, omega, FiberKernelParams(5e3, -2e-26, 1.3e-3, 0.0),
                     max_step=1e3, max_phase_deg=0.5)
    out = propagate(field, omega, FiberKernelParams(5e3, -2e-26, 1.3e-3, 0.0,
                                                    correlation_length=correlation_length),
                    max_step=1e3, max_phase_deg=0.5)
    assert np.array_equal(out, base)


def noise_field(n_pol, power, seed, n=2**12):
    rng = np.random.default_rng(seed)
    return (rng.standard_normal((n_pol, n)) + 1j * rng.standard_normal((n_pol, n))) * \
        np.sqrt(power / 2)


def omega_for(n=2**12, fs=1e12):
    return 2 * np.pi * np.fft.fftfreq(n, 1 / fs)


def relative_error(x, reference):
    return np.linalg.norm(x - reference) / np.linalg.norm(reference)


def run_fiber(a, p, seed, **kw):
    rng = np.random.default_rng(seed) if p.pmd_coefficient else None
    return propagate(a, omega_for(), p, rng, **{"max_step": 5e3, "max_phase_deg": 0.5, **kw})


@pytest.mark.parametrize("length, power, n_pol", [
    (80e3, 1e-3, 1),
    (80e3, 10e-3, 2),
    (125e3, 30e-3, 2),
    (400e3, 10e-3, 1),
])
@pytest.mark.parametrize("seed", [0, 1, 2])
def test_single_precision_error_is_below_the_step_error(length, power, n_pol, seed):
    a = noise_field(n_pol, power, seed)
    p = FiberKernelParams(length, B2, GAMMA, ALPHA)
    double = run_fiber(a, p, seed)
    single = run_fiber(a, p, seed, precision="single")
    finer = run_fiber(a, p, seed, max_phase_deg=0.25)
    assert single.dtype == np.complex64
    assert double.dtype == np.complex128
    assert relative_error(single, double) < relative_error(finer, double) / 3


@pytest.mark.parametrize("n_pol, pmd", [(1, 0.0), (2, 0.0), (2, D_P)])
@pytest.mark.parametrize("seed", [0, 1, 2])
def test_single_precision_follows_double_in_a_linear_fiber(n_pol, pmd, seed):
    a = noise_field(n_pol, 30e-3, seed)
    p = FiberKernelParams(125e3, B2, 0.0, ALPHA, pmd, L_C if pmd else None)
    assert relative_error(run_fiber(a, p, seed, precision="single"),
                          run_fiber(a, p, seed)) < 1e-5


@pytest.mark.parametrize("tolerance", [1e-5, 1e-4])
@pytest.mark.parametrize("seed", [0, 1])
def test_single_precision_with_local_error_stays_below_a_thousandth(tolerance, seed):
    a = noise_field(2, 10e-3, seed)
    p = FiberKernelParams(80e3, B2, GAMMA, ALPHA)
    assert relative_error(run_fiber(a, p, seed, local_error=tolerance, precision="single"),
                          run_fiber(a, p, seed, local_error=tolerance)) < 1e-3


@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("power", [1e-3, 30e-3])
def test_single_precision_keeps_the_energy_without_loss(n_pol, power):
    a = noise_field(n_pol, power, 3)
    p = FiberKernelParams(80e3, B2, GAMMA, 0.0)
    out = propagate(a, omega_for(), p, max_step=5e3, max_phase_deg=0.5, precision="single")
    assert np.sum(np.abs(out) ** 2) == pytest.approx(np.sum(np.abs(a) ** 2), rel=1e-3)


@pytest.mark.parametrize("precision", ["double", "single"])
@pytest.mark.parametrize("positions", [[0.0, 40e3, 80e3], [20e3, 80e3]])
def test_snapshots_keep_the_precision(precision, positions):
    p = FiberKernelParams(80e3, B2, GAMMA, ALPHA)
    out, snaps = propagate(noise_field(2, 1e-3, 4), omega_for(), p, max_step=5e3,
                           max_phase_deg=0.5, positions=positions, precision=precision)
    expected = np.complex64 if precision == "single" else np.complex128
    assert [s.dtype for s in [out, *snaps]] == [expected] * (len(positions) + 1)


@pytest.mark.parametrize("precision", ["float32", "half", "", "Double"])
@pytest.mark.parametrize("local_error", [None, 1e-5])
def test_unknown_precision_is_refused(precision, local_error):
    p = FiberKernelParams(10e3, B2, GAMMA, ALPHA)
    with pytest.raises(ValueError, match="precision"):
        propagate(noise_field(1, 1e-3, 0), omega_for(), p, max_step=5e3, max_phase_deg=0.5,
                  local_error=local_error, precision=precision)


gpu = pytest.mark.skipif(not gpu_available(), reason="sem GPU CUDA ou sem CuPy")


@gpu
@pytest.mark.parametrize("length, power, n_pol, gamma, pmd", [
    (80e3, 1e-3, 1, GAMMA, 0.0),
    (80e3, 10e-3, 2, GAMMA, 0.0),
    (125e3, 30e-3, 2, 0.0, D_P),
])
@pytest.mark.parametrize("seed", [0, 1])
def test_gpu_in_double_precision_matches_the_cpu(length, power, n_pol, gamma, pmd, seed):
    a = noise_field(n_pol, power, seed)
    p = FiberKernelParams(length, B2, gamma, ALPHA, pmd, L_C if pmd else None)
    on_gpu = run_fiber(a, p, seed, device="gpu")
    assert isinstance(on_gpu, np.ndarray)
    assert on_gpu.dtype == np.complex128
    assert relative_error(on_gpu, run_fiber(a, p, seed)) < 1e-10


@gpu
@pytest.mark.parametrize("length, power, n_pol", [(80e3, 1e-3, 1), (125e3, 30e-3, 2)])
@pytest.mark.parametrize("seed", [0, 1])
def test_gpu_in_single_precision_error_is_below_the_step_error(length, power, n_pol, seed):
    a = noise_field(n_pol, power, seed)
    p = FiberKernelParams(length, B2, GAMMA, ALPHA)
    double = run_fiber(a, p, seed)
    single = run_fiber(a, p, seed, precision="single", device="gpu")
    finer = run_fiber(a, p, seed, max_phase_deg=0.25)
    assert single.dtype == np.complex64
    assert relative_error(single, double) < relative_error(finer, double)


@gpu
@pytest.mark.parametrize("precision", ["double", "single"])
@pytest.mark.parametrize("local_error", [None, 1e-4])
def test_gpu_snapshots_come_back_to_the_host(precision, local_error):
    p = FiberKernelParams(80e3, B2, GAMMA, ALPHA)
    kw = {"max_step": 5e3, "max_phase_deg": 0.5, "positions": [0.0, 40e3, 80e3],
          "local_error": local_error, "precision": precision}
    a = noise_field(2, 1e-3, 5)
    out, snaps = propagate(a, omega_for(), p, device="gpu", **kw)
    cpu_out, cpu_snaps = propagate(a, omega_for(), p, **kw)
    assert all(isinstance(x, np.ndarray) for x in [out, *snaps])
    tolerance = 1e-10 if precision == "double" else 2e-3
    for x, y in zip([out, *snaps], [cpu_out, *cpu_snaps]):
        assert relative_error(x, y) < tolerance


@pytest.mark.parametrize("device", ["cuda", "CPU", ""])
@pytest.mark.parametrize("precision", ["double", "single"])
def test_unknown_device_is_refused(device, precision):
    p = FiberKernelParams(10e3, B2, GAMMA, ALPHA)
    with pytest.raises(ValueError, match="device"):
        propagate(noise_field(1, 1e-3, 0), omega_for(), p, max_step=5e3, max_phase_deg=0.5,
                  precision=precision, device=device)


@pytest.mark.parametrize("n_pol, pmd", [(1, 0.0), (2, 0.0), (2, D_P)])
@pytest.mark.parametrize("precision", ["double", "single"])
@pytest.mark.parametrize("local_error", [None, 1e-4])
@pytest.mark.parametrize("threads", [2, 4])
def test_fft_threads_do_not_change_the_field(n_pol, pmd, precision, local_error, threads):
    a = noise_field(n_pol, 10e-3, 6)
    p = FiberKernelParams(80e3, B2, GAMMA, ALPHA, pmd, L_C if pmd else None)
    kw = {"precision": precision, "local_error": local_error}
    assert np.array_equal(run_fiber(a, p, 6, threads=threads, **kw), run_fiber(a, p, 6, **kw))


@pytest.mark.parametrize("fft", ["fftw", "scipy", ""])
@pytest.mark.parametrize("threads", [1, 2])
def test_unknown_fft_is_refused(fft, threads):
    p = FiberKernelParams(10e3, B2, GAMMA, ALPHA)
    with pytest.raises(ValueError, match="fft"):
        propagate(noise_field(2, 1e-3, 0), omega_for(), p, max_step=5e3, max_phase_deg=0.5,
                  fft=fft, threads=threads)


@pytest.mark.skipif(not __import__("importlib").util.find_spec("mkl_fft"), reason="sem mkl_fft")
@pytest.mark.parametrize("n_pol, pmd", [(1, 0.0), (2, 0.0), (2, D_P)])
@pytest.mark.parametrize("seed", [0, 1])
def test_mkl_follows_numpy_in_a_linear_fiber(n_pol, pmd, seed):
    a = noise_field(n_pol, 30e-3, seed)
    p = FiberKernelParams(125e3, B2, 0.0, ALPHA, pmd, L_C if pmd else None)
    assert relative_error(run_fiber(a, p, seed, fft="mkl"), run_fiber(a, p, seed)) < 1e-12
