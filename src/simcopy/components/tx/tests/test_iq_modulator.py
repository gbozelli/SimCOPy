import numpy as np
import pytest

from simcopy.components.tx.iq_modulator import IQModulator
from simcopy.config.components import IQImpairments, IQMZMConfig
from simcopy.core.context import SimContext
from simcopy.core.grid import TimeGrid
from simcopy.core.signals import Domain, SignalError, SignalGeometry, Waveform

FS = 256e9
N = 512
IDEAL = IQMZMConfig(insertion_loss_db=0.0, extinction_ratio_db=np.inf)


def geometry(n_pol):
    return SignalGeometry(n_symbols=N // 8, bits_per_symbol=2, samples_per_symbol=8, n_pol=n_pol)


def carrier(power=1e-3, phase=0.3, domain=Domain.OPTICAL):
    s = np.zeros((2, N), dtype=complex)
    s[0] = np.sqrt(power) * np.exp(1j * phase)
    return Waveform(samples=s, grid=TimeGrid(FS, N), domain=domain, geometry=geometry(1),
                    reference_offset=75e9,
                    channel_id=1)


def drive(n_pol=1, seed=0, scale=1.0, domain=Domain.ELECTRICAL):
    rng = np.random.default_rng(seed)
    s = scale * (rng.uniform(-1, 1, (n_pol, N)) + 1j * rng.uniform(-1, 1, (n_pol, N)))
    return Waveform(samples=s, grid=TimeGrid(FS, N), domain=domain, geometry=geometry(n_pol))


def context():
    return SimContext(grid=TimeGrid(FS, N), root_seed=1)


@pytest.mark.parametrize("depth", [0.3, 0.7, 1.0])
@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("seed", [0, 1])
def test_predistortion_makes_the_field_linear(depth, n_pol, seed):
    c, d = carrier(), drive(n_pol, seed)
    y = IQModulator(IDEAL, drive_depth=depth, iq=IQImpairments(), predistortion=True)([c, d], context())
    for p in range(n_pol):
        expected = 0.5 * depth * d.samples[p] * c.samples[0] / np.sqrt(n_pol)
        assert y.samples[p] == pytest.approx(expected, abs=1e-12)


@pytest.mark.parametrize("depth", [0.5, 1.0])
@pytest.mark.parametrize("seed", [0, 1])
def test_without_predistortion_each_quadrature_is_a_sine(depth, seed):
    c, d = carrier(phase=0.0), drive(1, seed)
    y = IQModulator(IDEAL, drive_depth=depth, predistortion=False, iq=IQImpairments())([c, d], context()).samples[0]
    s = d.samples[0]
    expected = 0.5 * (np.sin(0.5 * np.pi * depth * s.real) + 1j * np.sin(0.5 * np.pi * depth * s.imag))
    assert y == pytest.approx(expected * np.sqrt(1e-3), abs=1e-12)


@pytest.mark.parametrize("depth, scale", [(0.5, 3.0), (0.7, 2.0), (1.0, 1.5), (1.0, 3.0)])
@pytest.mark.parametrize("seed", [0, 1])
def test_predistortion_clips_peaks_outside_the_range(depth, scale, seed):
    c, d = carrier(phase=0.0), drive(1, seed, scale)
    y = IQModulator(IDEAL, drive_depth=depth, iq=IQImpairments(), predistortion=True)([c, d], context()).samples[0] / np.sqrt(1e-3)
    assert np.max(np.abs(y.real)) <= 0.5 + 1e-12
    assert np.max(np.abs(y.imag)) <= 0.5 + 1e-12
    assert np.max(np.abs(y.real)) == pytest.approx(0.5, rel=1e-12)


@pytest.mark.parametrize("phase_deg", [-10.0, 5.0, 20.0])
@pytest.mark.parametrize("gain_db", [-1.0, 0.0, 2.0])
def test_quadrature_phase_and_gain_imbalance(phase_deg, gain_db):
    c, d = carrier(phase=0.0), drive(1, 2)
    iq = IQImpairments(phase_imbalance_deg=phase_deg, gain_imbalance_db=gain_db)
    y = IQModulator(IDEAL, iq, drive_depth=1.0, predistortion=True)([c, d], context()).samples[0] / np.sqrt(1e-3)
    s = d.samples[0]
    theta = np.pi / 2 + np.deg2rad(phase_deg)
    expected = 0.5 * (s.real + 10 ** (gain_db / 20) * np.exp(1j * theta) * s.imag)
    assert y == pytest.approx(expected, abs=1e-12)


@pytest.mark.parametrize("skew", [1e-12, 4e-12])
@pytest.mark.parametrize("seed", [0, 1])
def test_skew_delays_the_in_phase_arm(skew, seed):
    c = carrier(phase=0.0)
    t = np.arange(N) / FS
    s = np.sin(2 * np.pi * 4 * FS / N * t)
    d = Waveform(samples=(s + 1j * s)[None, :] * 0.5, grid=TimeGrid(FS, N), domain=Domain.ELECTRICAL,
                 geometry=geometry(1))
    y = IQModulator(IDEAL, IQImpairments(skew=skew), drive_depth=1.0, predistortion=True)([c, d], context()).samples[0] / np.sqrt(1e-3)
    delayed = 0.5 * np.sin(2 * np.pi * 4 * FS / N * (t - skew))
    assert y.real == pytest.approx(0.5 * delayed, abs=1e-9)
    assert y.imag == pytest.approx(0.5 * 0.5 * s, abs=1e-9)


@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("seed", [0, 3])
def test_output_keeps_the_carrier_identity(n_pol, seed):
    c = carrier()
    y = IQModulator(IDEAL, iq=IQImpairments(), drive_depth=1.0, predistortion=True)([c, drive(n_pol, seed)], context())
    assert (y.domain, y.n_pol, y.reference_offset, y.channel_id, y.geometry) == \
        (Domain.OPTICAL, 2, c.reference_offset, c.channel_id, c.geometry)
    if n_pol == 1:
        assert np.all(y.samples[1] == 0.0)


@pytest.mark.parametrize("inputs", ["one", "three", "not_a_list"])
@pytest.mark.parametrize("predistortion", [True, False])
def test_needs_carrier_and_drive(inputs, predistortion):
    c, d = carrier(), drive()
    xs = {"one": [c], "three": [c, d, d], "not_a_list": c}[inputs]
    with pytest.raises(SignalError, match="duas entradas"):
        IQModulator(IDEAL, predistortion=predistortion, iq=IQImpairments(), drive_depth=1.0)(xs, context())


@pytest.mark.parametrize("swap", ["carrier", "drive"])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_domains_are_checked(swap, n_pol):
    c = carrier(domain=Domain.ELECTRICAL) if swap == "carrier" else carrier()
    d = drive(n_pol, domain=Domain.OPTICAL) if swap == "drive" else drive(n_pol)
    with pytest.raises(SignalError, match="espera entrada"):
        IQModulator(IDEAL, iq=IQImpairments(), drive_depth=1.0, predistortion=True)([c, d], context())
