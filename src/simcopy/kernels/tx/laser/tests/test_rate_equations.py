import dataclasses
import numpy as np
import pytest
from simcopy.core.units import Q_ELECTRON, facet_power
from simcopy.kernels.tx.laser.rate_equations import (RateEquationParams, gain, derivatives,
                                                     steady_state, integrate)

PROFESSOR = RateEquationParams(
    gain_coefficient=3.526970094117647e-12, transparency_density=1.25e24,
    photon_lifetime=2.8931579685554005e-12, carrier_lifetime=2.1e-9, volume=1.8e-16,
    spontaneous_emission_rate=0.0, linewidth_enhancement=3.0)
N_TH = 1.348e24
I_TH = 0.01851200659398857
R_SP = 2.8803589101960785e27
LANGEVIN = dataclasses.replace(PROFESSOR, spontaneous_emission_rate=R_SP, linewidth_enhancement=0.0)

TAU_P_AGRAWAL = 1.2593408321736882e-12
I_TH_AGRAWAL = 0.018612835881208975


def _agrawal(volume, r_sp_number=0.0, eps_number=0.0):
    return RateEquationParams(
        gain_coefficient=6e3 * volume, transparency_density=1e8 / volume,
        photon_lifetime=TAU_P_AGRAWAL, carrier_lifetime=2e-9, volume=volume,
        spontaneous_emission_rate=r_sp_number / volume, gain_compression=eps_number * volume)

def _s_above_threshold(current, p=PROFESSOR, i_th=I_TH):
    return p.photon_lifetime * (current - i_th) / (Q_ELECTRON * p.volume)

def _increments(p, current, steps=20_000, seed=0, h=0.1e-12):
    n0, s0 = steady_state(current, p)
    n, s, phi = integrate(np.full(steps + 1, current), h, p, n0, s0, max_step=h,
                          rng=np.random.default_rng(seed))
    return h, n, s, phi

@pytest.mark.parametrize("n, s, eps, expected", [
    (1.3e24, 1e20, 0.0, 176348504705.88168),
    (1.3e24, 0.0, 1e-22, 176348504705.88168),
    (1.3e24, 1e20, 1e-22, 174585019658.82288),
    (1.25e24, 1e21, 1e-22, 0.0),
    (1.2e24, 1e20, 0.0, -176348504705.88168),
])
def test_gain(n, s, eps, expected):
    p = dataclasses.replace(PROFESSOR, gain_compression=eps)
    assert gain(n, s, p) == pytest.approx(expected, abs=1e-3, rel=1e-12)

@pytest.mark.parametrize("current, dn, ds, dphi", [
    (30e-3, 4.0356904289192e32, -1.6929456451764774e31, -253941846776.47162),
    (0.0, -6.366824695182072e32, -1.6929456451764774e31, -253941846776.47162),
])
def test_derivatives(current, dn, ds, dphi):
    got = derivatives(1.3e24, 1e20, current, PROFESSOR)
    assert got == pytest.approx((dn, ds, dphi), abs=0, rel=1e-7)

@pytest.mark.parametrize("eps", [0.0, 1e-23, 1e-22])
@pytest.mark.parametrize("s", [0.0, 1e20, 1e21])
def test_phase_uses_uncompressed_gain(eps, s):
    p = dataclasses.replace(PROFESSOR, gain_compression=eps)
    expected = 0.5 * 3.0 * (p.gain_coefficient * (1.3e24 - 1.25e24) - 1 / p.photon_lifetime)
    assert derivatives(1.3e24, s, 30e-3, p)[2] == pytest.approx(expected, abs=0, rel=1e-12)

@pytest.mark.parametrize("r_sp", [0.0, R_SP])
def test_spontaneous_emission_adds_to_photon_rate(r_sp):
    p = dataclasses.replace(PROFESSOR, spontaneous_emission_rate=r_sp)
    ds0 = derivatives(1.3e24, 1e20, 30e-3, PROFESSOR)[1]
    assert derivatives(1.3e24, 1e20, 30e-3, p)[1] - ds0 == pytest.approx(r_sp, rel=1e-3, abs=0)

@pytest.mark.parametrize("current", [1.01 * I_TH, 20e-3, 30e-3, 60e-3, 100e-3])
def test_steady_state_above_threshold(current):
    n, s = steady_state(current, PROFESSOR)
    assert s == pytest.approx(_s_above_threshold(current), abs=0, rel=1e-12)
    assert n == pytest.approx(N_TH, abs=0, rel=1e-12)

@pytest.mark.parametrize("current", [0.0, 5e-3, 10e-3, 0.99 * I_TH])
def test_steady_state_below_threshold_without_spontaneous_emission(current):
    n, s = steady_state(current, PROFESSOR)
    assert s == 0.0
    assert n == pytest.approx(PROFESSOR.carrier_lifetime * current / (Q_ELECTRON * PROFESSOR.volume),
                              abs=0, rel=1e-12)

@pytest.mark.parametrize("current", [5e-3, 10e-3, 0.9 * I_TH])
def test_steady_state_below_threshold_with_spontaneous_emission(current):
    p = dataclasses.replace(PROFESSOR, spontaneous_emission_rate=R_SP)
    n, s = steady_state(current, p)
    assert s == pytest.approx(R_SP * p.photon_lifetime / (1 - gain(n, s, p) * p.photon_lifetime),
                              abs=0, rel=1e-9)
    assert 0 < s < _s_above_threshold(2 * I_TH)

@pytest.mark.parametrize("ratio, photons, carriers", [
    (2.0, 146300.37494201775, 232344368.10802943),
    (3.0, 292600.7498840355, 232344368.10802943),
])
@pytest.mark.parametrize("volume", [1e-16, 1.8e-16, 1.0])
def test_steady_state_agrawal_exercise_3_8(ratio, photons, carriers, volume):
    n, s = steady_state(ratio * I_TH_AGRAWAL, _agrawal(volume))
    assert s * volume == pytest.approx(photons, abs=0, rel=1e-12)
    assert n * volume == pytest.approx(carriers, abs=0, rel=1e-12)

@pytest.mark.parametrize("volume", [1e-16, 1.8e-16, 1.0])
def test_steady_state_agrawal_exercise_3_10_with_spontaneous_emission(volume):
    p = _agrawal(volume, r_sp_number=2 / TAU_P_AGRAWAL)
    n, s = steady_state(2 * I_TH_AGRAWAL, p)
    assert s * volume == pytest.approx(146303.5141263201, abs=0, rel=1e-10)
    assert n * volume == pytest.approx(232342558.93250957, abs=0, rel=1e-10)

@pytest.mark.parametrize("eps", [1e-23, 1.8e-23, 1e-22])
@pytest.mark.parametrize("r_sp", [0.0, R_SP])
@pytest.mark.parametrize("current", [25e-3, 30e-3, 60e-3])
def test_steady_state_zeroes_derivatives_with_compression(eps, r_sp, current):
    p = dataclasses.replace(PROFESSOR, gain_compression=eps, spontaneous_emission_rate=r_sp)
    n, s = steady_state(current, p)
    dn, ds, _ = derivatives(n, s, current, p)
    assert abs(dn) * p.carrier_lifetime / n < 1e-12
    assert abs(ds) * p.photon_lifetime / s < 1e-12
    assert n > N_TH
    assert s < _s_above_threshold(current) * (1 + 1e-6)

@pytest.mark.parametrize("i_low, i_high", [(20e-3, 30e-3), (25e-3, 60e-3), (30e-3, 100e-3)])
def test_slope_efficiency(i_low, i_high):
    def pe(current):
        s = steady_state(current, PROFESSOR)[1]
        return facet_power(s, PROFESSOR.volume, 88174252.35294119, 2410.0, 1.2815779723541474e-19)
    assert (pe(i_high) - pe(i_low)) / (i_high - i_low) == \
        pytest.approx(0.2458870294799314, abs=0, rel=1e-9)

@pytest.mark.parametrize("current", [20e-3, 30e-3, 60e-3])
@pytest.mark.parametrize("dt, max_step", [(1e-12, 0.1e-12), (0.5e-12, 0.5e-12), (2e-12, 0.05e-12)])
def test_integrate_keeps_the_fixed_point(current, dt, max_step):
    n0, s0 = steady_state(current, PROFESSOR)
    n, s, _ = integrate(np.full(1000, current), dt, PROFESSOR, n0, s0, max_step=max_step)
    assert n == pytest.approx(np.full(1000, n0), abs=0, rel=1e-9)
    assert s == pytest.approx(np.full(1000, s0), abs=0, rel=1e-9)

@pytest.mark.parametrize("phi0", [0.0, 1.0, -2.5])
def test_integrate_starts_at_the_initial_state(phi0):
    n, s, phi = integrate(np.full(10, 30e-3), 1e-12, PROFESSOR, 1.3e24, 1e20, phi0=phi0)
    assert (n[0], s[0], phi[0]) == (1.3e24, 1e20, phi0)

@pytest.mark.parametrize("i_start, i_end", [(30e-3, 31e-3), (25e-3, 40e-3), (40e-3, 25e-3)])
def test_integrate_step_settles_to_new_steady_state(i_start, i_end):
    n0, s0 = steady_state(i_start, PROFESSOR)
    n, s, _ = integrate(np.full(20_000, i_end), 1e-12, PROFESSOR, n0, s0)
    assert s[-1] == pytest.approx(_s_above_threshold(i_end), abs=0, rel=1e-6)
    assert n[-1] == pytest.approx(N_TH, abs=0, rel=1e-6)

@pytest.mark.parametrize("dt", [1e-12, 0.5e-12])
def test_integrate_relaxation_oscillation(dt):
    n0, s0 = steady_state(30e-3, PROFESSOR)
    steps = int(round(8e-9 / dt))
    _, s, _ = integrate(np.full(steps, 31e-3), dt, PROFESSOR, n0, s0)
    x = s - _s_above_threshold(31e-3)
    t = np.arange(x.size) * dt
    i = np.where(np.diff(np.sign(x)) != 0)[0][:9]
    crossings = t[i] - x[i] * dt / (x[i + 1] - x[i])
    omega = np.pi / np.mean(np.diff(crossings))
    assert omega == pytest.approx(39003400152.31235, abs=0, rel=0.01)
    peaks = [k for k in range(1, x.size - 1) if x[k] > x[k - 1] and x[k] > x[k + 1]][:2]
    damping = np.log(x[peaks[0]] / x[peaks[1]]) / ((peaks[1] - peaks[0]) * dt)
    assert damping == pytest.approx(2447390140.743383, abs=0, rel=0.05)

@pytest.mark.parametrize("substeps", [2, 5, 10])
@pytest.mark.parametrize("i_start, i_end", [(20e-3, 30e-3), (30e-3, 22e-3)])
def test_integrate_substeps_equal_fine_grid(substeps, i_start, i_end):
    n0, s0 = steady_state(i_start, PROFESSOR)
    h = 0.1e-12
    coarse = np.linspace(i_start, i_end, 501)
    fine = np.linspace(i_start, i_end, 500 * substeps + 1)
    n_c, s_c, phi_c = integrate(coarse, substeps * h, PROFESSOR, n0, s0, max_step=h)
    n_f, s_f, phi_f = integrate(fine, h, PROFESSOR, n0, s0, max_step=h)
    assert s_c == pytest.approx(s_f[::substeps], abs=0, rel=1e-9)
    assert n_c == pytest.approx(n_f[::substeps], abs=0, rel=1e-9)
    assert phi_c == pytest.approx(phi_f[::substeps], abs=1e-9)

@pytest.mark.parametrize("rng", [None, 0])
def test_integrate_ensemble_equals_separate_runs(rng):
    p = PROFESSOR if rng is None else dataclasses.replace(PROFESSOR, spontaneous_emission_rate=0.0)
    current = np.linspace(20e-3, 30e-3, 300)
    states = [steady_state(20e-3, p), (1.3e24, 1e20), (1.2e24, 0.0)]
    n, s, phi = integrate(current, 1e-12, p, [e[0] for e in states], [e[1] for e in states])
    assert n.shape == s.shape == phi.shape == (3, 300)
    for m, (n0, s0) in enumerate(states):
        n_m, s_m, phi_m = integrate(current, 1e-12, p, n0, s0)
        assert np.array_equal(n[m], n_m) and np.array_equal(s[m], s_m)
        assert np.array_equal(phi[m], phi_m)

@pytest.mark.parametrize("seed", [0, 1])
@pytest.mark.parametrize("ratio", [2.0, 3.0])
def test_intensity_noise_variance_is_2_dss_h(seed, ratio):
    h, n, s, _ = _increments(LANGEVIN, ratio * I_TH, seed=seed)
    ds = derivatives(n[:-1], s[:-1], ratio * I_TH, LANGEVIN)[1]
    z = (np.diff(s) - ds * h) / np.sqrt(2 * R_SP * s[:-1] * h)
    assert np.var(z) == pytest.approx(1.0, abs=0, rel=0.05)

@pytest.mark.parametrize("seed", [0, 1])
@pytest.mark.parametrize("ratio", [2.0, 3.0])
def test_phase_noise_variance_is_2_dphiphi_h(seed, ratio):
    h, _, s, phi = _increments(LANGEVIN, ratio * I_TH, seed=seed)
    z = np.diff(phi) / np.sqrt(R_SP * h / (2 * s[:-1]))
    assert np.var(z) == pytest.approx(1.0, abs=0, rel=0.05)

@pytest.mark.parametrize("seed", [0, 1, 2])
def test_intensity_and_phase_noise_are_independent(seed):
    h, n, s, phi = _increments(LANGEVIN, 3 * I_TH, seed=seed)
    ds = derivatives(n[:-1], s[:-1], 3 * I_TH, LANGEVIN)[1]
    assert abs(np.corrcoef(np.diff(s) - ds * h, np.diff(phi))[0, 1]) < 0.05

@pytest.mark.parametrize("seed", [1, 2, 99])
def test_noise_is_reproducible_by_seed(seed):
    a = _increments(LANGEVIN, 3 * I_TH, steps=200, seed=seed)
    b = _increments(LANGEVIN, 3 * I_TH, steps=200, seed=seed)
    c = _increments(LANGEVIN, 3 * I_TH, steps=200, seed=seed + 1)
    assert np.array_equal(a[2], b[2]) and np.array_equal(a[3], b[3])
    assert not np.array_equal(a[2], c[2])

@pytest.mark.parametrize("n0, s0", [(0.0, 0.0), (1.3e24, 1e20)])
@pytest.mark.parametrize("seed", [0, 1])
def test_without_spontaneous_emission_noise_is_zero(n0, s0, seed):
    det = integrate(np.full(500, 30e-3), 1e-12, PROFESSOR, n0, s0)
    noisy = integrate(np.full(500, 30e-3), 1e-12, PROFESSOR, n0, s0, rng=np.random.default_rng(seed))
    for x, y in zip(det, noisy):
        assert np.array_equal(x, y)

@pytest.mark.parametrize("ratio", [0.0, 0.5, 0.9])
@pytest.mark.parametrize("seed", [0, 1])
def test_noise_below_threshold_keeps_photons_non_negative(ratio, seed):
    _, s, phi = integrate(np.full(2000, ratio * I_TH), 0.1e-12, LANGEVIN, 0.0, 0.0,
                          rng=np.random.default_rng(seed))
    assert np.all(s >= 0.0)
    assert np.all(np.isfinite(phi))

@pytest.mark.parametrize("alpha_h", [0.0, 3.0, 5.0])
def test_linewidth_follows_agrawal(alpha_h):
    p = dataclasses.replace(LANGEVIN, linewidth_enhancement=alpha_h)
    n0, s0 = steady_state(3 * I_TH, p)
    dt, j0, j1, j2 = 0.5e-12, 1500, 2100, 4100
    _, _, phi = integrate(np.full(j2 + 1, 3 * I_TH), dt, p, np.full(4000, n0),
                          np.full(4000, s0), max_step=dt, rng=np.random.default_rng(0))
    v1 = np.var(phi[:, j1] - phi[:, j0])
    v2 = np.var(phi[:, j2] - phi[:, j0])
    measured = (v2 - v1) / ((j2 - j1) * dt) / (2 * np.pi)
    expected = R_SP * (1 + alpha_h**2) / (4 * np.pi * s0)
    assert measured == pytest.approx(expected, abs=0, rel=0.15)
