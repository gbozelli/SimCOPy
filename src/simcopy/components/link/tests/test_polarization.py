import numpy as np
import pytest

from simcopy.components.link.polarization import (PolarizationBeamCombiner,
                                                  PolarizationBeamSplitter)
from simcopy.config.components import PolarizationBeamConfig
from simcopy.config.system import ConfigError
from simcopy.core.signal import Domain, Signal, SignalError, SignalGeometry, TimeGrid
from simcopy.kernels.link.polarization import combine, split

N = 512


def signal(n_pol=2, domain=Domain.OPTICAL, seed=0):
    rng = np.random.default_rng(seed)
    s = rng.standard_normal((n_pol, N)) + 1j * rng.standard_normal((n_pol, N))
    g = SignalGeometry(n_symbols=N // 8, bits_per_symbol=4, samples_per_symbol=8, n_pol=n_pol)
    return Signal(samples=s, grid=TimeGrid(64e9, N), domain=domain, geometry=g,
                  symbol_rate=8e9, reference_offset=25e9, channel_id=3)


@pytest.mark.parametrize("block", [PolarizationBeamSplitter, PolarizationBeamCombiner])
@pytest.mark.parametrize("seed", [0, 1])
def test_ideal_block_keeps_the_signal(block, seed):
    x = signal(seed=seed)
    y = block(PolarizationBeamConfig())(x, None)
    assert np.array_equal(y.samples, x.samples)
    assert (y.grid, y.symbol_rate, y.reference_offset, y.channel_id) == \
        (x.grid, x.symbol_rate, x.reference_offset, x.channel_id)


@pytest.mark.parametrize("config", [PolarizationBeamConfig(angle_deg=30.0),
                                    PolarizationBeamConfig(extinction_ratio_db=20.0,
                                                           insertion_loss_db=0.5)])
@pytest.mark.parametrize("seed", [0, 1])
def test_blocks_apply_the_kernels(config, seed):
    x = signal(seed=seed)
    args = (np.deg2rad(config.angle_deg), config.extinction_ratio_db, config.insertion_loss_db)
    assert PolarizationBeamSplitter(config)(x, None).samples == pytest.approx(
        split(x.samples, *args), abs=0)
    assert PolarizationBeamCombiner(config)(x, None).samples == pytest.approx(
        combine(x.samples, *args), abs=0)


@pytest.mark.parametrize("block", [PolarizationBeamSplitter, PolarizationBeamCombiner])
@pytest.mark.parametrize("n_pol, domain, message", [(1, Domain.OPTICAL, "duas polarizacoes"),
                                                    (2, Domain.ELECTRICAL, "optical")])
def test_blocks_refuse_what_is_not_a_dual_polarization_field(block, n_pol, domain, message):
    with pytest.raises(SignalError, match=message):
        block(PolarizationBeamConfig())(signal(n_pol, domain), None)


@pytest.mark.parametrize("kwargs, message", [
    ({"extinction_ratio_db": 0.0}, "extinction_ratio_db"),
    ({"extinction_ratio_db": -3.0}, "extinction_ratio_db"),
    ({"insertion_loss_db": -0.1}, "insertion_loss_db"),
])
def test_config_refuses_impossible_values(kwargs, message):
    with pytest.raises(ConfigError, match=message):
        PolarizationBeamConfig(**kwargs)
