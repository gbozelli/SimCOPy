import numpy as np
import pytest

from simcopy.components.link.wdm import Demultiplexer, Multiplexer
from simcopy.config.components import OpticalFilterConfig
from simcopy.config.link import MuxConfig
from simcopy.core.context import SimContext
from simcopy.core.signal import Domain, Signal, SignalError, SignalGeometry, TimeGrid
from simcopy.kernels.link.wdm import bandpass_response

FS = 64e9
N = 1024
DF = FS / N
SPACING = 160 * DF


def geometry(n_pol, sps=16):
    return SignalGeometry(n_symbols=N // sps, bits_per_symbol=1, samples_per_symbol=sps,
                          n_pol=n_pol)


def cw(power, reference_offset, n_pol=1, channel_id=None, sps=16, domain=Domain.OPTICAL):
    s = np.full((n_pol, N), np.sqrt(power / n_pol), dtype=complex)
    return Signal(samples=s, grid=TimeGrid(FS, N), domain=domain, geometry=geometry(n_pol, sps),
                  reference_offset=reference_offset, channel_id=channel_id)


def offsets(n_channels):
    return tuple((k - (n_channels - 1) / 2) * SPACING for k in range(n_channels))


def context():
    return SimContext(grid=TimeGrid(FS, N), root_seed=1)


def multiplexed(powers, mux=MuxConfig()):
    offs = offsets(len(powers))
    return Multiplexer(offs, mux)([cw(p, f) for p, f in zip(powers, offs)], context()), offs


@pytest.mark.parametrize("powers", [(1e-3,), (1e-3, 2e-3), (1e-3, 1e-3, 1e-3), (1e-3, 2e-3, 3e-3, 4e-3)])
@pytest.mark.parametrize("loss_db", [0.0, 3.0, 6.0])
def test_mux_power_is_the_sum_minus_insertion_loss(powers, loss_db):
    y, _ = multiplexed(powers, MuxConfig(insertion_loss_db=loss_db))
    assert y.power == pytest.approx(sum(powers) * 10 ** (-loss_db / 10), abs=0, rel=1e-9)


@pytest.mark.parametrize("n_channels", [1, 2, 3, 4])
@pytest.mark.parametrize("power", [1e-4, 1e-3])
def test_mux_puts_each_channel_at_its_optical_frequency(n_channels, power):
    y, offs = multiplexed([power] * n_channels)
    spectrum = np.sum(np.abs(np.fft.fft(y.samples, axis=1)) ** 2, axis=0)
    peaks = np.sort(y.grid.optical_frequency[np.argsort(spectrum)[-n_channels:]])
    assert peaks == pytest.approx(np.array(offs), abs=1e-6 * DF)


@pytest.mark.parametrize("n_channels", [1, 3])
@pytest.mark.parametrize("n_pol", [1, 2])
def test_mux_output_is_dual_polarization_at_band_center(n_channels, n_pol):
    offs = offsets(n_channels)
    xs = [cw(1e-3, f, n_pol, channel_id=k, sps=16 if k == 0 else 8) for k, f in enumerate(offs)]
    y = Multiplexer(offs)(xs, context())
    assert (y.n_pol, y.reference_offset, y.channel_id, y.geometry, y.domain) == \
        (2, 0.0, None, xs[0].geometry, Domain.OPTICAL)


@pytest.mark.parametrize("n_channels", [2, 3])
@pytest.mark.parametrize("missing", [1, -1])
def test_mux_refuses_wrong_number_of_inputs(n_channels, missing):
    offs = offsets(n_channels)
    xs = [cw(1e-3, f) for f in offs][:n_channels - 1] if missing == 1 else \
        [cw(1e-3, f) for f in offs] + [cw(1e-3, offs[0])]
    with pytest.raises(SignalError, match="entradas"):
        Multiplexer(offs)(xs, context())


@pytest.mark.parametrize("n_channels", [2, 3])
@pytest.mark.parametrize("error", [DF, -SPACING])
def test_mux_refuses_input_at_another_frequency(n_channels, error):
    offs = offsets(n_channels)
    xs = [cw(1e-3, f) for f in offs]
    xs[-1] = cw(1e-3, offs[-1] + error)
    with pytest.raises(SignalError, match="reference_offset"):
        Multiplexer(offs)(xs, context())


@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("n_channels", [1, 2])
def test_mux_refuses_electrical_input(n_pol, n_channels):
    offs = offsets(n_channels)
    xs = [cw(1e-3, f, n_pol, domain=Domain.ELECTRICAL) for f in offs]
    with pytest.raises(SignalError, match="optical"):
        Multiplexer(offs)(xs, context())


@pytest.mark.parametrize("kind, order", [("rectangular", None), ("supergaussian", 4)])
@pytest.mark.parametrize("n_channels", [2, 3])
def test_mux_filter_wider_than_the_tones_changes_nothing(kind, order, n_channels):
    f = OpticalFilterConfig(bandwidth=SPACING / 2, filter_type=kind, filter_order=order)
    plain, _ = multiplexed([1e-3] * n_channels)
    filtered, _ = multiplexed([1e-3] * n_channels, MuxConfig(optical_filter=f))
    assert filtered.samples == pytest.approx(plain.samples, abs=1e-12)


@pytest.mark.parametrize("n_channels", [2, 3, 4])
@pytest.mark.parametrize("bandwidth", [SPACING / 4, SPACING / 2])
def test_rectangular_demux_selects_one_channel(n_channels, bandwidth):
    powers = [1e-3 * (k + 1) for k in range(n_channels)]
    y, offs = multiplexed(powers)
    f = OpticalFilterConfig(bandwidth=bandwidth, filter_type="rectangular")
    for k, center in enumerate(offs):
        z = Demultiplexer(f, center, channel_id=k)(y, context())
        assert z.power == pytest.approx(powers[k], abs=0, rel=1e-9)


@pytest.mark.parametrize("order", [1, 2, 3])
@pytest.mark.parametrize("n_channels", [2, 3, 5])
def test_demux_output_power_is_the_filtered_sum(order, n_channels):
    powers = [1e-3 * (k + 1) for k in range(n_channels)]
    y, offs = multiplexed(powers)
    f = OpticalFilterConfig(bandwidth=SPACING, filter_type="supergaussian", filter_order=order)
    for k, center in enumerate(offs):
        z = Demultiplexer(f, center)(y, context())
        h = bandpass_response(np.array(offs), center, SPACING, "supergaussian", order)
        assert z.power == pytest.approx(np.sum(np.abs(h) ** 2 * powers), abs=0, rel=1e-9)


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("n_channels", [3, 5])
def test_center_channel_collects_more_crosstalk_than_edge(order, n_channels):
    y, offs = multiplexed([1e-3] * n_channels)
    f = OpticalFilterConfig(bandwidth=SPACING, filter_type="supergaussian", filter_order=order)
    leak = [Demultiplexer(f, c)(y, context()).power - 1e-3 for c in offs]
    middle = n_channels // 2
    assert leak[0] == pytest.approx(leak[-1], abs=0, rel=1e-9)
    assert leak[middle] > leak[0] > 0.0
    assert leak[middle] == pytest.approx(2 * leak[0], rel=0.05)


@pytest.mark.parametrize("n_channels", [2, 3])
@pytest.mark.parametrize("channel_id", [0, 1])
def test_demux_keeps_the_channel_in_place_and_sets_its_identity(n_channels, channel_id):
    y, offs = multiplexed([1e-3] * n_channels)
    g = geometry(1, sps=8)
    f = OpticalFilterConfig(bandwidth=SPACING / 2, filter_type="rectangular")
    z = Demultiplexer(f, offs[channel_id], channel_id=channel_id, geometry=g)(y, context())
    spectrum = np.sum(np.abs(np.fft.fft(z.samples, axis=1)) ** 2, axis=0)
    peak = z.grid.optical_frequency[np.argmax(spectrum)]
    assert peak == pytest.approx(offs[channel_id], abs=1e-6 * DF)
    assert (z.reference_offset, z.channel_id, z.geometry) == (0.0, channel_id, g)


@pytest.mark.parametrize("n_channels", [1, 3])
@pytest.mark.parametrize("kind, order", [("rectangular", None), ("supergaussian", 2)])
def test_demux_without_geometry_keeps_the_input_one(n_channels, kind, order):
    y, offs = multiplexed([1e-3] * n_channels)
    f = OpticalFilterConfig(bandwidth=SPACING / 2, filter_type=kind, filter_order=order)
    z = Demultiplexer(f, offs[0])(y, context())
    assert (z.geometry, z.channel_id) == (y.geometry, None)


@pytest.mark.parametrize("n_pol", [1, 2])
@pytest.mark.parametrize("center", [0.0, SPACING])
def test_demux_refuses_electrical_input(n_pol, center):
    f = OpticalFilterConfig(bandwidth=SPACING / 2, filter_type="rectangular")
    with pytest.raises(SignalError, match="optical"):
        Demultiplexer(f, center)(cw(1e-3, 0.0, n_pol, domain=Domain.ELECTRICAL), context())


@pytest.mark.parametrize("n_channels", [2, 3])
@pytest.mark.parametrize("other", [TimeGrid(2 * FS, N), TimeGrid(FS, N, t0=1e-9)])
def test_mux_refuses_inputs_on_different_grids(n_channels, other):
    offs = offsets(n_channels)
    xs = [cw(1e-3, f) for f in offs]
    xs[-1] = Signal(samples=xs[-1].samples, grid=other, domain=Domain.OPTICAL,
                    geometry=xs[-1].geometry, reference_offset=offs[-1])
    with pytest.raises(SignalError, match="grades diferentes"):
        Multiplexer(offs)(xs, context())

