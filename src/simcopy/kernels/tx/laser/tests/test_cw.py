import numpy as np
import pytest
from simcopy.kernels.tx.laser.cw import cw_field

DT = 1e-12


def _field(n, power=1e-3, linewidth=500e3, offset=0.0, seed=0, dt=DT):
    return cw_field(n, dt, power, linewidth, offset, np.random.default_rng(seed))

@pytest.mark.parametrize("power", [1e-6, 1e-3, 20e-3])
@pytest.mark.parametrize("linewidth", [0.0, 500e3, 1e9])
@pytest.mark.parametrize("offset", [0.0, 10e9, -37e9])
@pytest.mark.parametrize("seed", [0, 1])
def test_power_is_constant(power, linewidth, offset, seed):
    e = _field(4096, power, linewidth, offset, seed)
    assert np.abs(e)**2 == pytest.approx(np.full(4096, power), abs=0, rel=1e-12)

@pytest.mark.parametrize("n", [1, 2, 7, 4096])
def test_output_shape_and_type(n):
    e = _field(n)
    assert e.shape == (n,)
    assert np.iscomplexobj(e)

@pytest.mark.parametrize("linewidth, dt", [(500e3, 1e-12), (100e3, 1e-12), (1e6, 0.5e-12), (10e6, 2e-12)])
@pytest.mark.parametrize("seed", [2, 3])
def test_phase_increment_variance(linewidth, dt, seed):
    e = _field(200_001, linewidth=linewidth, seed=seed, dt=dt)
    dphi = np.angle(e[1:] * np.conj(e[:-1]))
    assert np.var(dphi) == pytest.approx(2 * np.pi * linewidth * dt, abs=0, rel=0.016)

@pytest.mark.parametrize("lag, expected", [(100, 0.7304026910486456), (300, 0.3896611373753468)])
@pytest.mark.parametrize("offset", [0.0, 25e9])
def test_autocorrelation_is_lorentzian(lag, expected, offset):
    e = _field(2**20, linewidth=1e9, offset=offset, seed=3)
    gamma = np.abs(np.mean(np.conj(e[:-lag]) * e[lag:])) / 1e-3
    assert gamma == pytest.approx(expected, abs=0.05)

@pytest.mark.parametrize("offset", [10e9, -10e9, 100e9, -250e9])
@pytest.mark.parametrize("seed", [4, 5])
def test_zero_linewidth_is_a_single_tone(offset, seed):
    fs = 1.024e12
    freq = -np.fft.fftfreq(1024, 1 / fs)
    e = _field(1024, linewidth=0.0, offset=offset, seed=seed, dt=1 / fs)
    spectrum = np.abs(np.fft.fft(e))**2
    k = np.argmin(np.abs(freq - offset))
    assert spectrum[k] / spectrum.sum() == pytest.approx(1.0, abs=1e-12)

@pytest.mark.parametrize("offset", [5e9, -5e9, 40e9])
def test_offset_sign_follows_carrier_convention(offset):
    e = _field(64, linewidth=0.0, offset=offset)
    rotation = np.angle(e[1] * np.conj(e[0]))
    assert rotation == pytest.approx(-2 * np.pi * offset * DT, abs=1e-12)

@pytest.mark.parametrize("n", [8, 64])
def test_initial_phase_is_uniform(n):
    phases = np.array([np.angle(_field(n, linewidth=0.0, seed=s)[0]) % (2 * np.pi)
                       for s in range(4000)])
    assert abs(np.mean(np.exp(1j * phases))) < 0.05
    quadrants = np.histogram(phases, bins=4, range=(0, 2 * np.pi))[0] / phases.size
    assert quadrants == pytest.approx(np.full(4, 0.25), abs=0.03)

@pytest.mark.parametrize("seed", [0, 1])
def test_without_noise_and_offset_the_field_is_constant(seed):
    e = _field(32, linewidth=0.0, seed=seed)
    assert np.all(e == e[0])

@pytest.mark.parametrize("seed", [7, 8, 123])
@pytest.mark.parametrize("linewidth", [500e3, 1e9])
def test_same_seed_same_field(seed, linewidth):
    a = _field(1000, linewidth=linewidth, seed=seed)
    b = _field(1000, linewidth=linewidth, seed=seed)
    c = _field(1000, linewidth=linewidth, seed=seed + 1)
    assert np.array_equal(a, b)
    assert not np.array_equal(a, c)



def numpy_cw_field(n_samples, dt, power, linewidth, freq_offset, rng):
    phi0 = rng.uniform(0.0, 2 * np.pi)
    dphi = rng.normal(0, np.sqrt(2 * np.pi * linewidth * dt), n_samples - 1)
    phi = phi0 + np.concatenate(([0.0], np.cumsum(dphi)))
    return np.sqrt(power) * np.exp(1j * (-2 * np.pi * freq_offset * dt * np.arange(n_samples) + phi))


@pytest.mark.parametrize("n", [1, 2, 1000, 2**14])
@pytest.mark.parametrize("power", [1e-3, 20e-3])
@pytest.mark.parametrize("linewidth", [0.0, 500e3, 1e9])
@pytest.mark.parametrize("offset", [0.0, -75e9, 2e9])
@pytest.mark.parametrize("seed", [0, 1])
def test_field_matches_the_numpy_formula(n, power, linewidth, offset, seed):
    got = cw_field(n, DT, power, linewidth, offset, np.random.default_rng(seed))
    expected = numpy_cw_field(n, DT, power, linewidth, offset, np.random.default_rng(seed))
    assert got.shape == (n,)
    assert got == pytest.approx(expected, abs=1e-14 * np.sqrt(power))


@pytest.mark.parametrize("n", [1, 64])
@pytest.mark.parametrize("seed", [0, 2])
def test_field_keeps_the_draws(n, seed):
    a, b = np.random.default_rng(seed), np.random.default_rng(seed)
    cw_field(n, DT, 1e-3, 1e6, 0.0, a)
    numpy_cw_field(n, DT, 1e-3, 1e6, 0.0, b)
    assert a.standard_normal(5) == pytest.approx(b.standard_normal(5), abs=0)
