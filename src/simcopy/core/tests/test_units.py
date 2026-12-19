from pytest import approx
import numpy as np
import pytest

from simcopy.core import units

@pytest.mark.parametrize("db, exp", [
  (-10, 0.1), (0, 1), (3, 1.995262), (10, 10),
])
def test_db_to_lin(db, exp):
  assert units.db_to_lin(db) == approx(exp, rel=1e-6, abs=0)

@pytest.mark.parametrize("lin, exp", [
  (0.1, -10), (1, 0), (1.995262, 3), (10, 10),
])
def test_lin_to_db(lin, exp):
  assert units.lin_to_db(lin) == approx(exp, rel=1e-6, abs=0)

@pytest.mark.parametrize("dbm, exp", [
  (-10, 0.0001), (0, 0.001), (3, 0.001995262), (10, 0.01),
])
def test_dbm_to_w(dbm, exp):
  assert units.dbm_to_w(dbm) == approx(exp, rel=1e-6, abs=0)

@pytest.mark.parametrize("w, exp", [
  (0.0001, -10), (0.001, 0), (0.001995262, 3), (0.01, 10),
])
def test_w_to_dbm(w, exp):
  assert units.w_to_dbm(w) == approx(exp, rel=1e-6, abs=0)

@pytest.mark.parametrize("a, exp", [
  (1, 0.2303), (2, 0.4605), (5, 1.1513), (10, 2.3026),
])
def test_db_per_m_to_np_per_m(a, exp):
  assert units.db_per_m_to_np_per_m(a) == approx(exp, abs=5e-5)

@pytest.mark.parametrize("wavelength, exp", [
  (1330e-9, 225.41e12), (1550e-9, 193.41e12), (850e-9, 352.70e12), (1310e-9, 228.85e12),
])
def test_wavelength_to_frequency(wavelength, exp):
  assert units.wavelength_to_frequency(wavelength) == approx(exp, abs=0.005e12)

@pytest.mark.parametrize("frequency, exp", [
  (225.41e12, 1330e-9), (193.41e12, 1550e-9), (352.70e12, 850e-9), (228.85e12, 1310e-9),
])
def test_frequency_to_wavelength(frequency, exp):
  assert units.frequency_to_wavelength(frequency) == approx(exp, abs=0.05e-9)

@pytest.mark.parametrize("d, wavelength, exp", [
  (2e-6, 1330e-9, -1.87816e-27), (17e-6, 1550e-9, -2.16826e-26),
  (-80e-6, 850e-9, 3.06851e-26), (0.0, 1310e-9, 0.0),
])
def test_beta2_from_dispersion(d, wavelength, exp):
  assert units.beta2_from_dispersion(d, wavelength) == approx(exp, rel=1e-6, abs=0)

@pytest.mark.parametrize("d, slope, wavelength, exp", [
  (2e-6, 85.0, 1330e-9, 7.76113e-41), (17e-6, 58.0, 1550e-9, 1.30036e-40),
  (0.0, 90.0, 1310e-9, 7.47010e-41), (15.5e-6, -20.0, 1550e-9, 0.0),
])
def test_beta3_from_dispersion(d, slope, wavelength, exp):
  assert units.beta3_from_dispersion(d, slope, wavelength) == approx(exp, rel=1e-5, abs=0)

@pytest.mark.parametrize("n2, effective_area, wavelength, exp", [
  (2.6e-20, 80e-12, 1550e-9, 1.3174421e-3), (3.2e-20, 10e-12, 1550e-9, 1.2971737e-2),
  (2.6e-20, 65e-12, 1310e-9, 1.9185299e-3), (0.0, 80e-12, 1550e-9, 0.0),
])
def test_gamma_from_n2(n2, effective_area, wavelength, exp):
  assert units.gamma_from_n2(n2, effective_area, wavelength) == approx(exp, rel=1e-6, abs=0)

@pytest.mark.parametrize("length, attenuation, exp", [
  (10e3, 5e-5, 9445.82), (25e3, 8e-5, 20034.15),
  (100e3, 4e-5, 65349.68), (50e3, 0.0, 50e3),
])
def test_effective_length(length, attenuation, exp):
  assert units.effective_length(length, attenuation) == approx(exp, abs=0.005)

@pytest.mark.parametrize("number, volume, exp", [
  (2.25e8, 1.8e-16, 1.25e24), (1e8, 1e-16, 1e24), (1e8, 1.0, 1e8), (0.0, 1.8e-16, 0.0),
])
def test_number_to_density(number, volume, exp):
  assert units.number_to_density(number, volume) == approx(exp, rel=1e-12, abs=0)

@pytest.mark.parametrize("density, volume, exp", [
  (1.25e24, 1.8e-16, 2.25e8), (1e24, 1e-16, 1e8), (1e8, 1.0, 1e8), (0.0, 1.8e-16, 0.0),
])
def test_density_to_number(density, volume, exp):
  assert units.density_to_number(density, volume) == approx(exp, rel=1e-12, abs=0)

@pytest.mark.parametrize("x", [3.7e20, 1.25e24, 2.25e8, 1.0])
@pytest.mark.parametrize("volume", [1e-16, 1.8e-16, 1.0])
def test_density_round_trip(x, volume):
  assert units.number_to_density(units.density_to_number(x, volume), volume) == \
      approx(x, rel=1e-12, abs=0)

@pytest.mark.parametrize("gain_number_form, volume, exp", [
  (6e3, 1e-16, 6e-13), (1e4, 1e-16, 1e-12), (1.9594e4, 1.8e-16, 3.52692e-12), (6e3, 1.0, 6e3),
])
def test_gain_coefficient_from_number_form(gain_number_form, volume, exp):
  assert units.gain_coefficient_from_number_form(gain_number_form, volume) == \
      approx(exp, rel=1e-12, abs=0)

@pytest.mark.parametrize("photons, exp", [
  (146300.37494201775, 0.00413773335687485), (0.0, 0.0), (1.0, 2.8282452e-8),
])
@pytest.mark.parametrize("volume", [1e-16, 1.8e-16, 1.0])
def test_facet_power(photons, exp, volume):
  pe = units.facet_power(photons / volume, volume, 88174252.35294119, 5005.647198115303,
                         1.2815779723541474e-19)
  assert pe == approx(exp, rel=1e-7, abs=0)

@pytest.mark.parametrize("coefficient", [0.04e-12 / np.sqrt(1e3), 0.1e-12 / np.sqrt(1e3), 1.0])
def test_pmd_mean_to_rms(coefficient):
    assert units.pmd_mean_to_rms(coefficient) == \
        approx(coefficient / np.sqrt(8 / (3 * np.pi)), abs=0, rel=1e-12)

@pytest.mark.parametrize("coefficient", [0.04e-12 / np.sqrt(1e3), 0.1e-12 / np.sqrt(1e3), 1.0])
def test_pmd_rms_to_mean_undoes_mean_to_rms(coefficient):
    assert units.pmd_rms_to_mean(units.pmd_mean_to_rms(coefficient)) == \
        approx(coefficient, abs=0, rel=1e-12)

@pytest.mark.parametrize("coefficient", [0.0, 0.04, 0.1, 1.0])
def test_pmd_ps_sqrt_km_to_si(coefficient):
    assert units.pmd_ps_sqrt_km_to_si(coefficient) == \
        approx(coefficient * 1e-12 / np.sqrt(1000.0), abs=0, rel=1e-12)

@pytest.mark.parametrize("length", [1e3, 80e3])
def test_pmd_ps_sqrt_km_gives_the_dgd_in_ps(length):
    dgd = units.pmd_ps_sqrt_km_to_si(0.1) * np.sqrt(length)
    assert dgd == approx(0.1e-12 * np.sqrt(length / 1e3), abs=0, rel=1e-12)
