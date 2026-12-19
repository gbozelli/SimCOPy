import dataclasses
import numpy as np
import pytest
from simcopy.core.units import Q_ELECTRON
from simcopy.kernels.tx.laser.rate_equations import (RateEquationParams, gain, steady_state,
                                                     integrate)
from simcopy.kernels.tx.laser.small_signal import (linearize, modulation_response,
                                                   normalized_modulation_response, bandwidth_3db)

PROFESSOR = RateEquationParams(
    gain_coefficient=3.526970094117647e-12, transparency_density=1.25e24,
    photon_lifetime=2.8931579685554005e-12, carrier_lifetime=2.1e-9, volume=1.8e-16,
    spontaneous_emission_rate=0.0, linewidth_enhancement=3.0)
R_SP = 2.8803589101960785e27
AGRAWAL_EPS = dataclasses.replace(PROFESSOR, gain_compression=1.8e-23)
STRONG_EPS = dataclasses.replace(PROFESSOR, gain_compression=1e-22)
CASES = [PROFESSOR, AGRAWAL_EPS, dataclasses.replace(AGRAWAL_EPS, spontaneous_emission_rate=R_SP)]


def _agrawal_closed_form(current, p):
    s = steady_state(current, p)[1]
    gamma_n = 1 / p.carrier_lifetime + p.gain_coefficient * s
    omega_r = np.sqrt(p.gain_coefficient * s / p.photon_lifetime - gamma_n**2 / 4)
    return omega_r, gamma_n / 2

def _lock_in(f, i0, di, p, dt=0.5e-12, max_step=0.05e-12, settle=3e-9):
    periods = max(4, int(np.ceil(2e-9 * f)))
    n_settle = int(round(settle / dt))
    n_meas = int(round(periods / f / dt))
    t = np.arange(n_settle + n_meas + 1) * dt
    n0, s0 = steady_state(i0, p)
    _, s, _ = integrate(i0 + di * np.sin(2 * np.pi * f * t), dt, p, n0, s0, max_step=max_step)
    tt, x = t[n_settle:n_settle + n_meas], s[n_settle:n_settle + n_meas]
    c = 2 * np.mean((x - x.mean()) * np.exp(-2j * np.pi * f * tt))
    return 1j * c / di

@pytest.mark.parametrize("current, omega_r, gamma_r", [
    (31e-3, 39003400152.31235, 2447390140.743383),
])
def test_linearize_without_compression_matches_agrawal_literal(current, omega_r, gamma_r):
    ss = linearize(current, PROFESSOR)
    assert ss.omega_r == pytest.approx(omega_r, abs=0, rel=1e-12)
    assert ss.gamma_r == pytest.approx(gamma_r, abs=0, rel=1e-12)

@pytest.mark.parametrize("current", [20e-3, 31e-3, 60e-3, 100e-3])
def test_linearize_without_compression_matches_agrawal_formula(current):
    ss = linearize(current, PROFESSOR)
    omega_r, gamma_r = _agrawal_closed_form(current, PROFESSOR)
    assert ss.omega_r == pytest.approx(omega_r, abs=0, rel=1e-12)
    assert ss.gamma_r == pytest.approx(gamma_r, abs=0, rel=1e-12)

@pytest.mark.parametrize("p", CASES)
@pytest.mark.parametrize("current", [25e-3, 31e-3, 60e-3])
def test_linearize_returns_the_steady_state(p, current):
    ss = linearize(current, p)
    assert (ss.carrier_density, ss.photon_density) == steady_state(current, p)

@pytest.mark.parametrize("p", CASES)
@pytest.mark.parametrize("current", [25e-3, 31e-3, 60e-3])
def test_coefficients_match_numerical_jacobian(p, current):
    ss = linearize(current, p)
    n, s = ss.carrier_density, ss.photon_density
    dn, ds = 1e-7 * n, 1e-7 * s
    def ds_dt(n_, s_):
        return (gain(n_, s_, p) - 1 / p.photon_lifetime) * s_ + p.spontaneous_emission_rate
    def dn_dt(n_, s_):
        return -gain(n_, s_, p) * s_ - n_ / p.carrier_lifetime
    assert (ds_dt(n + dn, s) - ds_dt(n - dn, s)) / (2 * dn) == pytest.approx(ss.a_sn, rel=1e-6)
    assert (ds_dt(n, s + ds) - ds_dt(n, s - ds)) / (2 * ds) == pytest.approx(-ss.gamma_p, rel=1e-4, abs=1e3)
    assert (dn_dt(n, s + ds) - dn_dt(n, s - ds)) / (2 * ds) == pytest.approx(-ss.a_ns, rel=1e-6)
    assert (dn_dt(n + dn, s) - dn_dt(n - dn, s)) / (2 * dn) == pytest.approx(-ss.gamma_n, rel=1e-6)

@pytest.mark.parametrize("p", CASES + [STRONG_EPS])
@pytest.mark.parametrize("current", [25e-3, 31e-3, 60e-3])
def test_omega_r_squared_identity(p, current):
    ss = linearize(current, p)
    a = ss.gamma_p * ss.gamma_n + ss.a_sn * ss.a_ns
    assert ss.omega_r_squared + ss.gamma_r**2 == pytest.approx(a, abs=0, rel=1e-12)

@pytest.mark.parametrize("p, current", [(PROFESSOR, 31e-3), (AGRAWAL_EPS, 60e-3), (STRONG_EPS, 31e-3)])
def test_normalized_response_is_one_at_dc(p, current):
    assert normalized_modulation_response(0.0, current, p) == pytest.approx(1.0, abs=1e-15)

@pytest.mark.parametrize("p", CASES + [STRONG_EPS])
@pytest.mark.parametrize("current", [25e-3, 31e-3, 60e-3])
def test_bandwidth_is_where_response_halves(p, current):
    f3 = bandwidth_3db(current, p)
    assert abs(normalized_modulation_response(f3, current, p)) == pytest.approx(0.5, abs=0, rel=1e-12)

@pytest.mark.parametrize("current, expected", [(31e-3, 10751871555.94604)])
def test_bandwidth_literal(current, expected):
    assert bandwidth_3db(current, PROFESSOR) == pytest.approx(expected, abs=0, rel=1e-12)

@pytest.mark.parametrize("p", CASES)
@pytest.mark.parametrize("current", [25e-3, 31e-3, 60e-3])
def test_response_below_bandwidth_stays_above_half(p, current):
    f = np.linspace(0, bandwidth_3db(current, p), 200, endpoint=False)
    assert np.all(np.abs(normalized_modulation_response(f, current, p)) > 0.5)

@pytest.mark.parametrize("p", CASES)
@pytest.mark.parametrize("f", [1e12, 5e12])
def test_response_falls_as_one_over_frequency_squared(p, f):
    ss = linearize(31e-3, p)
    a = ss.gamma_p * ss.gamma_n + ss.a_sn * ss.a_ns
    h = normalized_modulation_response(f, 31e-3, p)
    assert abs(h) * (2 * np.pi * f)**2 / a == pytest.approx(1.0, abs=0, rel=1e-3)
    assert abs(np.angle(h)) == pytest.approx(np.pi, abs=2e-2)

@pytest.mark.parametrize("ratio", [1.1, 1.7, 3.2])
@pytest.mark.parametrize("volume_scale", [0.5, 1.0, 2.0])
def test_dc_response_without_compression_is_steady_state_slope(ratio, volume_scale):
    p = dataclasses.replace(PROFESSOR, volume=PROFESSOR.volume * volume_scale)
    current = ratio * 0.01851200659398857 * volume_scale
    expected = p.photon_lifetime / (Q_ELECTRON * p.volume)
    assert abs(modulation_response(0.0, current, p)) == pytest.approx(expected, abs=0, rel=1e-12)

@pytest.mark.parametrize("p", CASES)
@pytest.mark.parametrize("current", [31e-3, 60e-3])
def test_dc_response_matches_numerical_derivative(p, current):
    slope = (steady_state(current + 1e-6, p)[1] - steady_state(current - 1e-6, p)[1]) / 2e-6
    assert abs(modulation_response(0.0, current, p)) == pytest.approx(slope, abs=0, rel=1e-8)

@pytest.mark.parametrize("f", [1e9, 5e9, 10e9, 18e9])
@pytest.mark.parametrize("p, current", [(AGRAWAL_EPS, 60e-3), (PROFESSOR, 31e-3)])
def test_response_matches_integrator(f, p, current):
    measured = _lock_in(f, current, 0.05e-3, p)
    theory = modulation_response(f, current, p)
    assert abs(measured) == pytest.approx(abs(theory), abs=0, rel=0.015)
    assert abs(np.angle(measured / theory)) < 0.02

@pytest.mark.parametrize("current", [60e-3, 80e-3])
def test_strong_compression_is_overdamped(current):
    ss = linearize(current, STRONG_EPS)
    assert ss.omega_r_squared < 0
    assert np.isnan(ss.omega_r)
    n0, s0 = steady_state(current - 0.1e-3, STRONG_EPS)
    _, s, _ = integrate(np.full(6000, current), 0.5e-12, STRONG_EPS, n0, s0, max_step=0.05e-12)
    x = s - ss.photon_density
    assert np.count_nonzero(np.diff(np.sign(x)) != 0) == 0

@pytest.mark.parametrize("current", [5e-3, 10e-3])
def test_linearize_below_threshold_without_spontaneous_emission(current):
    ss = linearize(current, PROFESSOR)
    g = gain(ss.carrier_density, 0.0, PROFESSOR)
    assert ss.photon_density == 0.0
    assert ss.a_sn == 0.0
    assert ss.gamma_p == pytest.approx(1 / PROFESSOR.photon_lifetime - g, abs=0, rel=1e-12)
    assert ss.gamma_n == pytest.approx(1 / PROFESSOR.carrier_lifetime, abs=0, rel=1e-12)
