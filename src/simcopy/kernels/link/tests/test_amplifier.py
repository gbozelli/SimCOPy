import numpy as np
import pytest
from simcopy.kernels.link.amplifier import ase_psd, nsp_from_noise_figure, amplify


def _field(n_pol, n, seed=0):
    rng = np.random.default_rng(seed)
    return rng.standard_normal((n_pol, n)) + 1j * rng.standard_normal((n_pol, n))

@pytest.mark.parametrize("n_sp, gain, frequency, expected", [
    (1.5, 100.0, 193.1e12, 1.900048806758025e-17),
    (2.0, 10.0, 193.1e12, 2.3030894627369998e-18),
    (1.0, 1000.0, 195e12, 1.2907915955707499e-16),
    (1.5, 1.0, 193.1e12, 0.0),
])
def test_ase_psd(n_sp, gain, frequency, expected):
    assert ase_psd(n_sp, gain, frequency) == pytest.approx(expected, abs=1e-30, rel=1e-9)

@pytest.mark.parametrize("n_sp", [1.0, 1.3, 2.0, 4.5])
@pytest.mark.parametrize("gain", [1.5, 10.0, 100.0, 1e4])
def test_nsp_inverts_noise_figure(n_sp, gain):
    noise_figure = 2 * n_sp * (1 - 1 / gain) + 1 / gain
    assert nsp_from_noise_figure(noise_figure, gain) == pytest.approx(n_sp, abs=0, rel=1e-12)

@pytest.mark.parametrize("noise_figure_db", [3.0, 4.5, 6.0])
def test_nsp_tends_to_half_noise_figure(noise_figure_db):
    f = 10 ** (noise_figure_db / 10)
    assert nsp_from_noise_figure(f, 1e9) == pytest.approx(f / 2, abs=0, rel=1e-8)

@pytest.mark.parametrize("gain", [1.0, 10.0, 316.2])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("psd", [0.0, 1e-17])
def test_gain_without_rng_is_exact(gain, n_pol, psd):
    a = _field(n_pol, 64)
    out = amplify(a, gain, psd, 1e12)
    assert out.shape == (2, 64)
    assert out[:n_pol] == pytest.approx(np.sqrt(gain) * a, abs=0, rel=1e-12)
    if n_pol == 1:
        assert np.all(out[1] == 0)

@pytest.mark.parametrize("psd, fs", [(1e-17, 1e12), (2e-18, 2.56e11), (5e-16, 1e11)])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_ase_power_per_polarization(psd, fs, n_pol):
    noise = amplify(np.zeros((n_pol, 200_000)), 10.0, psd, fs, np.random.default_rng(1))
    for row in noise:
        assert np.var(row.real) == pytest.approx(psd * fs / 2, abs=0, rel=0.02)
        assert np.var(row.imag) == pytest.approx(psd * fs / 2, abs=0, rel=0.02)
        assert abs(np.mean(row)) < 5 * np.sqrt(psd * fs / 200_000)

@pytest.mark.parametrize("seed", [0, 1, 2])
def test_ase_is_independent_between_polarizations_and_quadratures(seed):
    noise = amplify(np.zeros((2, 100_000)), 10.0, 1e-17, 1e12, np.random.default_rng(seed))
    parts = np.vstack([noise.real, noise.imag])
    corr = np.corrcoef(parts)
    assert np.abs(corr - np.eye(4)).max() < 0.02

@pytest.mark.parametrize("seed", [0, 5])
def test_zero_psd_ignores_rng(seed):
    a = _field(2, 64)
    assert np.array_equal(amplify(a, 10.0, 0.0, 1e12, np.random.default_rng(seed)), amplify(a, 10.0, 0.0, 1e12))

@pytest.mark.parametrize("seed", [3, 4])
def test_same_seed_same_noise(seed):
    a = _field(2, 64)
    x = amplify(a, 10.0, 1e-17, 1e12, np.random.default_rng(seed))
    y = amplify(a, 10.0, 1e-17, 1e12, np.random.default_rng(seed))
    z = amplify(a, 10.0, 1e-17, 1e12, np.random.default_rng(seed + 1))
    assert np.array_equal(x, y)
    assert not np.array_equal(x, z)

@pytest.mark.parametrize("gains", [[1.5, 10.0, 1e4], [100.0, 2.0]])
@pytest.mark.parametrize("noise_figure", [1.0, 3.16])
def test_nsp_accepts_gain_arrays(gains, noise_figure):
    expected = [nsp_from_noise_figure(noise_figure, g) for g in gains]
    assert nsp_from_noise_figure(noise_figure, np.array(gains)) == \
        pytest.approx(expected, abs=0, rel=1e-12)

@pytest.mark.parametrize("gain", [1.0, 0.5, 0.0, np.array([10.0, 1.0]), np.array([0.5, 2.0])])
@pytest.mark.parametrize("noise_figure", [1.0, 3.16])
def test_nsp_needs_gain_above_one(gain, noise_figure):
    with pytest.raises(ValueError, match="ganho"):
        nsp_from_noise_figure(noise_figure, gain)
