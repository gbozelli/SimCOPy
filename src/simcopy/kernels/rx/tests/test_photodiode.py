import numpy as np
import pytest
from simcopy.core.units import Q_ELECTRON, K_BOLTZMANN
from simcopy.kernels.rx.photodiode import photocurrent, thermal_density, receiver_noise


@pytest.mark.parametrize("responsivity", [0.8, 1.0])
@pytest.mark.parametrize("dark", [0.0, 5e-9])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_photocurrent_sums_polarizations(responsivity, dark, n_pol):
    rng = np.random.default_rng(0)
    a = rng.standard_normal((n_pol, 32)) + 1j * rng.standard_normal((n_pol, 32))
    expected = responsivity * np.sum(np.abs(a)**2, axis=0) + dark
    assert photocurrent(a, responsivity, dark) == pytest.approx(expected, abs=0, rel=1e-12)

@pytest.mark.parametrize("phase", [0.0, 1.0, np.pi])
def test_photocurrent_ignores_phase(phase):
    a = np.array([[1.0 + 2.0j, 0.5j]]) * np.exp(1j * phase)
    assert photocurrent(a, 1.0) == pytest.approx([5.0, 0.25], abs=1e-12)

@pytest.mark.parametrize("temperature, load, nf, expected", [
    (300.0, 50.0, 1.0, 1.820318e-11),
    (300.0, 1000.0, 1.0, 4.070355e-12),
    (290.0, 50.0, 2.0, 2.531049e-11),
])
def test_thermal_density(temperature, load, nf, expected):
    assert thermal_density(temperature, load, nf) == pytest.approx(expected, abs=0, rel=1e-6)

@pytest.mark.parametrize("current", [1e-4, 1e-3])
@pytest.mark.parametrize("fs", [1e11, 1e12])
def test_shot_noise_variance(current, fs):
    noise = receiver_noise(np.full(200_000, current), fs, np.random.default_rng(1), shot=True)
    assert np.var(noise) == pytest.approx(Q_ELECTRON * current * fs, abs=0, rel=0.02)

@pytest.mark.parametrize("thermal", [1e-11, 2.5e-11])
@pytest.mark.parametrize("fs", [1e11, 1e12])
def test_thermal_noise_variance(thermal, fs):
    noise = receiver_noise(np.zeros(200_000), fs, np.random.default_rng(2), thermal=thermal, shot=False)
    assert np.var(noise) == pytest.approx(thermal**2 * fs / 2, abs=0, rel=0.02)

@pytest.mark.parametrize("seed", [0, 1])
def test_shot_and_thermal_add(seed):
    fs, current, thermal = 1e12, 1e-3, 2e-11
    noise = receiver_noise(np.full(200_000, current), fs, np.random.default_rng(seed), thermal=thermal, shot=True)
    assert np.var(noise) == pytest.approx(Q_ELECTRON * current * fs + thermal**2 * fs / 2, rel=0.02)

@pytest.mark.parametrize("current", [-1e-3, 0.0])
def test_shot_noise_vanishes_without_positive_current(current):
    noise = receiver_noise(np.full(1000, current), 1e12, np.random.default_rng(3), shot=True)
    assert np.all(noise == 0)

@pytest.mark.parametrize("seed", [4, 5])
def test_shot_flag_off(seed):
    noise = receiver_noise(np.full(100, 1e-3), 1e12, np.random.default_rng(seed), shot=False)
    assert np.all(noise == 0)

@pytest.mark.parametrize("temperature", [290.0, 300.0])
def test_thermal_density_squared_is_4ktf_over_r(temperature):
    assert thermal_density(temperature, 50.0, 3.0)**2 == \
        pytest.approx(4 * K_BOLTZMANN * temperature * 3.0 / 50.0, rel=1e-12)
