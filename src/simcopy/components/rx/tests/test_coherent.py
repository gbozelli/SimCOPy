from dataclasses import replace
import numpy as np
import pytest

from simcopy.components.rx.coherent import CoherentFrontEnd, LockedLocalOscillator
from simcopy.config.components import PhotodiodeConfig
from simcopy.core.context import SimContext
from simcopy.core.device import gpu_available
from simcopy.core.signal import Domain, Signal, SignalError, SignalGeometry, TimeGrid

RS = 32e9
FS = 256e9
N = 1024
QUIET = PhotodiodeConfig(shot_noise=False, thermal_noise_density=0.0)


def field(x, y=None, channel_id=0, domain=Domain.OPTICAL):
    x = np.broadcast_to(np.asarray(x, dtype=complex), (N,))
    y = np.zeros(N, dtype=complex) if y is None else np.broadcast_to(np.asarray(y, dtype=complex), (N,))
    g = SignalGeometry(n_symbols=N // 8, bits_per_symbol=2, samples_per_symbol=8, n_pol=2)
    return Signal(samples=np.array([x, y]), grid=TimeGrid(FS, N), domain=domain, geometry=g,
                  reference_offset=75e9, channel_id=channel_id)


def laser(power=1e-3, linewidth_seed=0):
    phase = np.cumsum(np.random.default_rng(linewidth_seed).normal(0, 0.05, N))
    return field(np.sqrt(power) * np.exp(1j * phase))


def context(seed=1):
    return SimContext(grid=TimeGrid(FS, N), root_seed=seed)


@pytest.mark.parametrize("power", [1e-3, 10e-3])
@pytest.mark.parametrize("seed", [0, 1])
def test_locked_lo_copies_the_laser_with_the_requested_power(power, seed):
    tx = laser(1e-3, seed)
    lo = LockedLocalOscillator(power)(tx, context())
    assert lo.power == pytest.approx(power, rel=1e-12)
    ratio = lo.samples[0] / tx.samples[0]
    assert ratio == pytest.approx(np.full(N, np.sqrt(power / 1e-3), dtype=complex), rel=1e-12)


@pytest.mark.parametrize("offset_bins", [-8, 3, 20])
@pytest.mark.parametrize("seed", [0, 1])
def test_locked_lo_offset_is_a_pure_frequency_shift(offset_bins, seed):
    offset = offset_bins * FS / N
    tx = laser(1e-3, seed)
    lo = LockedLocalOscillator(1e-3, offset)(tx, context())
    beat = lo.samples[0] * np.conj(tx.samples[0]) / 1e-3
    t = TimeGrid(FS, N).time
    assert beat == pytest.approx(np.exp(-2j * np.pi * offset * t), abs=1e-12)


@pytest.mark.parametrize("power", [1e-3, 5e-3])
@pytest.mark.parametrize("domain", [Domain.ELECTRICAL])
def test_locked_lo_checks_its_input(power, domain):
    lo = LockedLocalOscillator(power)
    with pytest.raises(SignalError, match="optical"):
        lo(field(1e-2, domain=domain), context())
    with pytest.raises(SignalError, match="potencia"):
        lo(field(0.0), context())


@pytest.mark.parametrize("signal", [0.01, 0.01j, 0.02 * np.exp(0.7j)])
@pytest.mark.parametrize("responsivity", [0.8, 1.0])
@pytest.mark.parametrize("lo_phase", [0.0, 1.2])
def test_single_polarization_output_is_r_times_signal_times_conj_lo(signal, responsivity, lo_phase):
    lo_field = np.sqrt(1e-3) * np.exp(1j * lo_phase)
    pd = PhotodiodeConfig(responsivity=responsivity, shot_noise=False, thermal_noise_density=0.0)
    y = CoherentFrontEnd(pd, RS, id="rx.frontend", n_pol=1)([field(signal, 0.05), field(lo_field)], context())
    expected = responsivity * signal * np.conj(lo_field)
    assert y.samples.shape == (1, N)
    assert y.samples[0] == pytest.approx(np.full(N, expected), abs=1e-15)


@pytest.mark.parametrize("signal", [(0.01, 0.02j), (0.03, -0.01)])
@pytest.mark.parametrize("lo_power", [1e-3, 4e-3])
def test_polarization_diversity_splits_the_lo(signal, lo_power):
    lo_field = np.sqrt(lo_power)
    y = CoherentFrontEnd(QUIET, RS, n_pol=2, id="rx.frontend")([field(*signal), field(lo_field)], context())
    for p in range(2):
        expected = signal[p] * lo_field / np.sqrt(2)
        assert y.samples[p] == pytest.approx(np.full(N, expected), abs=1e-15)


@pytest.mark.parametrize("dark", [1e-9, 100e-9])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_dark_current_cancels_in_balanced_detection(dark, n_pol):
    pd = PhotodiodeConfig(dark_current=dark, shot_noise=False, thermal_noise_density=0.0)
    xs = [field(0.01, 0.02), field(np.sqrt(1e-3))]
    with_dark = CoherentFrontEnd(pd, RS, n_pol=n_pol, id="rx.frontend")(xs, context()).samples
    without = CoherentFrontEnd(QUIET, RS, n_pol=n_pol, id="rx.frontend")(xs, context()).samples
    assert with_dark == pytest.approx(without, abs=1e-15)


@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("seed", [1, 2])
def test_noise_is_reproducible_and_independent_per_photodiode(n_pol, seed):
    fe = CoherentFrontEnd(PhotodiodeConfig(), RS, n_pol=n_pol, id="rx.frontend")
    xs = [field(0.0, 0.0), field(np.sqrt(1e-3))]
    a = fe(xs, context(seed)).samples
    assert np.array_equal(a, fe(xs, context(seed)).samples)
    assert abs(np.mean(a[0].real * a[0].imag)) < 0.1 * np.std(a[0].real) * np.std(a[0].imag)


@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("channel_id", [0, 2])
def test_output_is_electrical_with_the_signal_identity(n_pol, channel_id):
    s = field(0.01, 0.01, channel_id=channel_id)
    y = CoherentFrontEnd(QUIET, RS, n_pol=n_pol, id="rx.frontend")([s, field(np.sqrt(1e-3))], context())
    assert (y.domain, y.n_pol, y.channel_id, y.geometry) == \
        (Domain.ELECTRICAL, n_pol, channel_id, replace(s.geometry, n_pol=n_pol))


@pytest.mark.parametrize("channel_id", [0, 2])
@pytest.mark.parametrize("powers", [(0.01, 0.01), (0.02, 0.0)])
def test_single_polarization_receiver_detects_only_x(channel_id, powers):
    s = field(*powers, channel_id=channel_id)
    y = CoherentFrontEnd(QUIET, RS, n_pol=1, id="rx.frontend")([s, field(np.sqrt(1e-3))], context())
    x_only = CoherentFrontEnd(QUIET, RS, n_pol=1, id="rx.frontend")([field(powers[0], channel_id=channel_id),
                                                   field(np.sqrt(1e-3))], context())
    assert y.samples.shape[0] == y.geometry.n_pol == 1
    assert y.samples == pytest.approx(x_only.samples, abs=0)


@pytest.mark.parametrize("inputs", ["one", "three", "not_a_list"])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_needs_signal_and_lo(inputs, n_pol):
    s, lo = field(0.01), field(0.03)
    xs = {"one": [s], "three": [s, lo, lo], "not_a_list": s}[inputs]
    with pytest.raises(SignalError, match="duas entradas"):
        CoherentFrontEnd(QUIET, RS, n_pol=n_pol, id="rx.frontend")(xs, context())


@pytest.mark.parametrize("swap", ["signal", "lo"])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_domains_are_checked(swap, n_pol):
    s = field(0.01, domain=Domain.ELECTRICAL) if swap == "signal" else field(0.01)
    lo = field(0.03, domain=Domain.ELECTRICAL) if swap == "lo" else field(0.03)
    with pytest.raises(SignalError, match="optical"):
        CoherentFrontEnd(QUIET, RS, n_pol=n_pol, id="rx.frontend")([s, lo], context())


@pytest.mark.parametrize("signal", [0.01, 0.02j])
@pytest.mark.parametrize("responsivity", [0.8, 1.0])
def test_polarization_diversity_needs_two_polarizations(signal, responsivity):
    s = field(signal)
    one = Signal(samples=s.samples[:1], grid=s.grid, domain=s.domain, geometry=s.geometry)
    pd = PhotodiodeConfig(responsivity=responsivity, shot_noise=False, thermal_noise_density=0.0)
    with pytest.raises(SignalError, match="diversidade"):
        CoherentFrontEnd(pd, RS, n_pol=2, id="rx.frontend")([one, field(0.03)], context())



@pytest.mark.skipif(not gpu_available(), reason="sem GPU CUDA ou sem CuPy")
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("noisy", [False, True])
@pytest.mark.parametrize("seed", [0, 1])
def test_front_end_on_the_gpu_matches_the_cpu(n_pol, noisy, seed):
    pd = PhotodiodeConfig() if noisy else QUIET
    fe = CoherentFrontEnd(pd, RS, id="rx.frontend", n_pol=n_pol)
    rng = np.random.default_rng(seed)
    x = field(rng.standard_normal(N) * 1e-2 + 1j * rng.standard_normal(N) * 1e-2,
              rng.standard_normal(N) * 1e-2)
    cpu = fe([x, laser()], context(seed)).samples
    gpu = fe([x, laser()], replace(context(seed), device="gpu")).samples
    assert isinstance(gpu, np.ndarray)
    assert gpu == pytest.approx(cpu, abs=1e-13 * float(np.max(np.abs(cpu))))
