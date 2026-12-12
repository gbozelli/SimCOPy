import numpy as np
import pytest
from pytest import approx

from simcopy.core import units
from simcopy.core.context import SimContext, rng_from_seed
from simcopy.core.grid import TimeGrid
from simcopy.core.signals import Bits, DigitalSignal, Domain, SignalGeometry, Waveform


@pytest.mark.parametrize("symbol_rate, sps, n_pol, launch_dbm, length, root_seed", [
    (10e9, 16, 1, 0.0, 20e3, 0),
    (10e9, 16, 2, 0.0, 20e3, 0),
    (32e9, 8, 1, 3.0, 80e3, 1),
    (59.84e9, 4, 2, -3.0, 1e3, 7),
])
def test_core_bits_to_bits(symbol_rate, sps, n_pol, launch_dbm, length, root_seed):
    attenuation = 0.2e-3
    g = SignalGeometry(n_symbols=1024, bits_per_symbol=1, samples_per_symbol=sps, n_pol=n_pol)
    grid = TimeGrid(symbol_rate * sps, g.n_samples)
    ctx = SimContext(grid, root_seed)

    bits = Bits(rng_from_seed(1, "bits").integers(0, 2, (n_pol, g.n_symbols)), g)

    amplitude = np.sqrt(units.dbm_to_w(launch_dbm))
    field = amplitude * np.repeat(bits.data, sps, axis=1).astype(complex)
    tx = Waveform(field, grid, Domain.OPTICAL, g)

    loss = np.exp(-units.db_per_m_to_np_per_m(attenuation) * length)
    rx = tx.with_samples(tx.samples * np.sqrt(loss))
    rx.require(Domain.OPTICAL, "receptor")

    loss_db = units.w_to_dbm(rx.power) - units.w_to_dbm(tx.power)
    assert loss_db == approx(-attenuation * length)

    noise = 0.01 * amplitude * ctx.rng_for("rx", "noise").standard_normal(rx.samples.shape)
    sampled = DigitalSignal(rx.samples + noise, symbol_rate, g).symbol_samples(sps // 2)
    threshold = 0.5 * amplitude * np.sqrt(loss)
    np.testing.assert_array_equal(sampled.real > threshold, bits.data)