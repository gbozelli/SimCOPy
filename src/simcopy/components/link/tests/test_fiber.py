import numpy as np
import pytest

from simcopy.components.link.fiber import PMD_MIN_STEPS, Fiber, fiber_kernel_params
from simcopy.config.resolve import resolve_fiber
from simcopy.config.link import BirefringenceConfig, FiberConfig
from simcopy.core.context import SimContext
from simcopy.core.grid import TimeGrid
from simcopy.core.signals import Domain, SignalError, SignalGeometry, Waveform

FREQUENCY = 193.1e12
FS = 64e9
N = 2 ** 11
NO_PMD = BirefringenceConfig(enabled=False)


def waveform(power=1e-3, n_pol=2, seed=0, domain=Domain.OPTICAL, reference_offset=0.0,
             channel_id=None):
    rng = np.random.default_rng(seed)
    s = rng.standard_normal((n_pol, N)) + 1j * rng.standard_normal((n_pol, N))
    s *= np.sqrt(power / np.sum(np.mean(np.abs(s) ** 2, axis=1)))
    geometry = SignalGeometry(n_symbols=N // 16, bits_per_symbol=1, samples_per_symbol=16,
                              n_pol=n_pol)
    return Waveform(samples=s, grid=TimeGrid(FS, N), domain=domain, geometry=geometry,
                    reference_offset=reference_offset,
                    channel_id=channel_id)


def context(seed=1):
    return SimContext(grid=TimeGrid(FS, N), root_seed=seed)


def linear(length, attenuation=0.2e-3, dispersion=16e-6, birefringence=NO_PMD):
    return FiberConfig(length=length, attenuation=attenuation, dispersion=dispersion, n2=0.0,
                       birefringence=birefringence)


@pytest.mark.parametrize("slope", [None, 0.08e3])
@pytest.mark.parametrize("length", [1e3, 80e3])
def test_kernel_params_follow_the_resolved_fiber(length, slope):
    cfg = FiberConfig(length=length, dispersion_slope=slope)
    r = resolve_fiber(cfg, FREQUENCY)
    p = fiber_kernel_params(cfg, r)
    assert (p.length, p.beta2, p.gamma, p.alpha_np, p.beta3) == \
        (length, r.beta2, r.gamma, r.alpha_np, r.beta3)


@pytest.mark.parametrize("coefficient", [0.0, 0.05e-12 / np.sqrt(1e3), 0.1e-12 / np.sqrt(1e3)])
@pytest.mark.parametrize("correlation_length", [10.0, 50.0])
@pytest.mark.parametrize("enabled", [True, False])
def test_kernel_params_carry_pmd_only_when_enabled(coefficient, correlation_length, enabled):
    b = BirefringenceConfig(pmd_coefficient=coefficient, correlation_length=correlation_length,
                            enabled=enabled)
    cfg = FiberConfig(length=10e3, birefringence=b)
    p = fiber_kernel_params(cfg, resolve_fiber(cfg, FREQUENCY))
    assert p.pmd_coefficient == (coefficient if enabled else 0.0)
    assert p.correlation_length == correlation_length


@pytest.mark.parametrize("attenuation", [0.0, 0.2e-3, 0.35e-3])
@pytest.mark.parametrize("length", [1e3, 20e3, 80e3])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_loss_without_dispersion(length, attenuation, n_pol):
    x = waveform(n_pol=n_pol)
    y = Fiber(linear(length, attenuation, dispersion=0.0), FREQUENCY, id="fiber", max_step=5e3, max_phase_deg=0.5, local_error=None)(x, context())
    factor = 10 ** (-attenuation * length / 20)
    assert y.samples == pytest.approx(factor * x.samples, abs=1e-12 * np.sqrt(x.power))


@pytest.mark.parametrize("dispersion", [-4e-6, 16e-6])
@pytest.mark.parametrize("length", [10e3, 80e3])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_dispersion_only_changes_the_spectral_phase(length, dispersion, n_pol):
    x = waveform(n_pol=n_pol)
    y = Fiber(linear(length, 0.0, dispersion), FREQUENCY, id="fiber", max_step=5e3, max_phase_deg=0.5, local_error=None)(x, context())
    before = np.abs(np.fft.fft(x.samples, axis=1))
    after = np.abs(np.fft.fft(y.samples, axis=1))
    assert after == pytest.approx(before, rel=1e-9, abs=1e-9 * before.max())
    assert not np.allclose(y.samples, x.samples)


@pytest.mark.parametrize("seed", [1, 2, 3])
@pytest.mark.parametrize("length", [5e3, 40e3])
def test_pmd_conserves_power_per_frequency(seed, length):
    b = BirefringenceConfig(pmd_coefficient=0.5e-12 / np.sqrt(1e3), correlation_length=50.0)
    x = waveform()
    y = Fiber(linear(length, 0.0, birefringence=b), FREQUENCY, id="fiber", max_step=5e3, max_phase_deg=0.5, local_error=None)(x, context(seed))
    before = np.sum(np.abs(np.fft.fft(x.samples, axis=1)) ** 2, axis=0)
    after = np.sum(np.abs(np.fft.fft(y.samples, axis=1)) ** 2, axis=0)
    assert after == pytest.approx(before, rel=1e-9, abs=1e-9 * before.max())
    assert np.mean(np.abs(y.samples[0]) ** 2) != pytest.approx(np.mean(np.abs(x.samples[0]) ** 2),
                                                              rel=1e-6)


@pytest.mark.parametrize("length, max_step, expected", [
    (20e3, 5e3, 20e3 / PMD_MIN_STEPS), (100e3, 5e3, 5e3), (40e3, 1e3, 1e3), (5e3, 5e3, 500.0),
])
@pytest.mark.parametrize("seed", [1, 2])
def test_pmd_limits_the_step(length, max_step, expected, seed):
    fiber = Fiber(FiberConfig(length=length), FREQUENCY, max_step=max_step, id="fiber", max_phase_deg=0.5, local_error=None)
    rng, step = fiber._pmd(waveform(), context(seed))
    assert isinstance(rng, np.random.Generator)
    assert step == pytest.approx(expected, abs=0, rel=1e-12)


@pytest.mark.parametrize("birefringence", [NO_PMD, BirefringenceConfig(pmd_coefficient=0.0)])
@pytest.mark.parametrize("max_step", [1e3, 5e3])
def test_no_pmd_keeps_the_step(birefringence, max_step):
    fiber = Fiber(FiberConfig(length=20e3, birefringence=birefringence), FREQUENCY,
                  max_step=max_step, id="fiber", max_phase_deg=0.5, local_error=None)
    assert fiber._pmd(waveform(), context()) == (None, max_step)


@pytest.mark.parametrize("max_step", [1e3, 5e3])
@pytest.mark.parametrize("length", [10e3, 80e3])
def test_single_polarization_passes_without_pmd_and_warns(max_step, length):
    fiber = Fiber(linear(length, birefringence=BirefringenceConfig()), FREQUENCY,
                  max_step=max_step, id="fiber", max_phase_deg=0.5, local_error=None)
    with pytest.warns(UserWarning, match="PMD"):
        assert fiber._pmd(waveform(n_pol=1), context()) == (None, max_step)


@pytest.mark.parametrize("seed", [1, 2, 3])
@pytest.mark.parametrize("fiber_id", ["span0.fiber", "span1.fiber"])
def test_pmd_is_reproducible_per_seed_and_id(seed, fiber_id):
    cfg = linear(10e3, 0.0, birefringence=BirefringenceConfig(pmd_coefficient=0.5e-12 / np.sqrt(1e3)))
    x = waveform()
    first = Fiber(cfg, FREQUENCY, id=fiber_id, max_step=5e3, max_phase_deg=0.5, local_error=None)(x, context(seed)).samples
    again = Fiber(cfg, FREQUENCY, id=fiber_id, max_step=5e3, max_phase_deg=0.5, local_error=None)(x, context(seed)).samples
    other = Fiber(cfg, FREQUENCY, id=fiber_id + "2", max_step=5e3, max_phase_deg=0.5, local_error=None)(x, context(seed)).samples
    assert again == pytest.approx(first, abs=0, rel=1e-15)
    assert not np.allclose(other, first)


@pytest.mark.parametrize("length", [10e3, 80e3])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_along_matches_separate_propagations(length, n_pol):
    cfg = linear(length)
    x = waveform(n_pol=n_pol)
    positions = [0.0, length / 2, length]
    out = Fiber(cfg, FREQUENCY, id="fiber", max_step=5e3, max_phase_deg=0.5, local_error=None).along(x, context(), positions)
    half = Fiber(linear(length / 2), FREQUENCY, id="fiber", max_step=5e3, max_phase_deg=0.5, local_error=None)(x, context())
    full = Fiber(cfg, FREQUENCY, id="fiber", max_step=5e3, max_phase_deg=0.5, local_error=None)(x, context())
    scale = np.sqrt(x.power)
    assert len(out) == 3
    assert out[0].samples == pytest.approx(x.samples, abs=0, rel=1e-15)
    assert out[1].samples == pytest.approx(half.samples, abs=1e-9 * scale)
    assert out[2].samples == pytest.approx(full.samples, abs=1e-9 * scale)


@pytest.mark.parametrize("power", [1e-3, 50e-3])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_nonlinear_phase_keeps_power_without_loss(power, n_pol):
    cfg = FiberConfig(length=20e3, attenuation=0.0, birefringence=NO_PMD)
    x = waveform(power, n_pol=n_pol)
    y = Fiber(cfg, FREQUENCY, id="fiber", max_step=5e3, max_phase_deg=0.5, local_error=None)(x, context())
    assert y.power == pytest.approx(x.power, abs=0, rel=1e-9)


@pytest.mark.parametrize("reference_offset", [0.0, -50e9, 50e9])
@pytest.mark.parametrize("channel_id", [None, 1])
def test_output_keeps_grid_geometry_channel_and_reference(reference_offset, channel_id):
    x = waveform(reference_offset=reference_offset, channel_id=channel_id)
    y = Fiber(FiberConfig(length=10e3), FREQUENCY, id="fiber", max_step=5e3, max_phase_deg=0.5, local_error=None)(x, context())
    assert (y.grid, y.geometry, y.reference_offset, y.channel_id, y.domain, y.n_pol) == \
        (x.grid, x.geometry, reference_offset, channel_id, Domain.OPTICAL, 2)


@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("method", ["__call__", "along"])
def test_electrical_input_is_refused(n_pol, method):
    fiber = Fiber(linear(10e3), FREQUENCY, id="fiber", max_step=5e3, max_phase_deg=0.5, local_error=None)
    x = waveform(n_pol=n_pol, domain=Domain.ELECTRICAL)
    with pytest.raises(SignalError, match="optical"):
        if method == "along":
            fiber.along(x, context(), [10e3])
        else:
            fiber(x, context())


@pytest.mark.parametrize("tolerance", [1e-4, 1e-6])
@pytest.mark.parametrize("length", [10e3, 80e3])
def test_local_error_reaches_the_kernel(tolerance, length):
    from simcopy.kernels.link.fiber.ssfm import propagate
    cfg = FiberConfig(length=length, birefringence=NO_PMD)
    fiber = Fiber(cfg, FREQUENCY, local_error=tolerance, id="fiber", max_step=5e3, max_phase_deg=0.5)
    x = waveform(1e-2)
    expected = propagate(x.samples, x.grid.omega, fiber.params, local_error=tolerance, max_step=5e3, max_phase_deg=0.5)
    assert fiber(x, context()).samples == pytest.approx(expected, abs=0, rel=1e-15)
