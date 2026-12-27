import numpy as np
import pytest
from simcopy.core.signal import TimeGrid
from simcopy.core.context import SimContext, rng_from_seed

mock_time_grid = TimeGrid(1e12, 16)
mock_ctx = SimContext(mock_time_grid, root_seed=0)

@pytest.mark.parametrize("ch1, ch2, key1, key2, low, high, n", [
    (0, 0, "a", "a", 0, 2, 10000),
    (1, 1, "b", "b", 0, 2, 10000),
    (1, 1, "b", "b", 0, 4, 20000),
])
def test_same_key_same_sequence(ch1, ch2, key1, key2, low, high, n):
    a = mock_ctx.rng_for(ch1, key1).integers(low, high, n)
    b = mock_ctx.rng_for(ch2, key2).integers(low, high, n)
    assert np.array_equal(a, b)

@pytest.mark.parametrize("ch1, ch2, key1, key2, low, high, n", [
    (0, 1, "a", "a", 0, 2, 10000),
    (1, 2, "a", "a", 0, 2, 10000),
    (1, 3, "a", "a", 0, 4, 20000),
])
def test_different_channels_are_independent(ch1, ch2, key1, key2, low, high, n):
    a = mock_ctx.rng_for(ch1, key1).integers(low, high, n)
    b = mock_ctx.rng_for(ch2, key2).integers(low, high, n)
    assert not np.array_equal(a, b)
    assert abs(np.corrcoef(a, b)[0, 1]) < 0.05

@pytest.mark.parametrize("ch1, ch2, key1, key2, low, high, n", [
    (0, 0, "a", "b", 0, 2, 10000),
    (1, 1, "a", "c", 0, 2, 10000),
    (1, 1, "a", "b", -1, 4, 20000),
])
def test_keys_are_independent(ch1, ch2, key1, key2, low, high, n):
    a = mock_ctx.rng_for(ch1, key1).integers(low, high, n)
    b = mock_ctx.rng_for(ch2, key2).integers(low, high, n)
    assert not np.array_equal(a, b)
    assert abs(np.corrcoef(a, b)[0, 1]) < 0.05

@pytest.mark.parametrize("s1, s2, ch1, ch2, key1, key2, low, high, n", [
    (0, 1, 0, 0, "a", "a", 0, 2, 10000),
    (0, 1, 1, 1, "a", "a", 0, 2, 10000),
    (0, 1, 1, 1, "a", "a", -1, 3, 20000),
])
def test_different_root_seeds_produce_different_sequences(s1, s2, ch1, ch2, key1, key2, low, high, n):
    ctx1 = SimContext(mock_time_grid, root_seed=s1)
    ctx2 = SimContext(mock_time_grid, root_seed=s2)
    assert not np.array_equal(ctx1.rng_for(ch1, key1).integers(low, high, n),
                              ctx2.rng_for(ch2, key2).integers(low, high, n))
    assert abs(np.corrcoef(ctx1.rng_for(ch1, key1).integers(low, high, n),
                            ctx2.rng_for(ch2, key2).integers(low, high, n))[0, 1]) < 0.05

@pytest.mark.parametrize("sampling_rate1, n_samples1, sampling_rate2, n_samples2", [
    (1e12, 16, 1e12, 32),
    (1e12, 32, 2e12, 32),
    (2e12, 16, 4e12, 64),
])
def test_different_time_grids_produce_same_sequences(sampling_rate1, n_samples1, sampling_rate2, n_samples2):
    grid1 = TimeGrid(sampling_rate1, n_samples1)
    grid2 = TimeGrid(sampling_rate2, n_samples2)
    ctx1 = SimContext(grid1, root_seed=0)
    ctx2 = SimContext(grid2, root_seed=0)
    assert np.array_equal(ctx1.rng_for(0, "a").integers(0, 2, 10000),
                          ctx2.rng_for(0, "a").integers(0, 2, 10000))

@pytest.mark.parametrize("seed1, seed2, key1, key2, low, high, n", [
    (0, 0, "a", "a", 0, 2, 10000),
    (7, 7, "b", "b", 0, 2, 10000),
    (12345, 12345, "a", "a", 0, 4, 20000),
])
def test_channel_seed_same_sequence(seed1, seed2, key1, key2, low, high, n):
    a = rng_from_seed(seed1, key1).integers(low, high, n)
    b = rng_from_seed(seed2, key2).integers(low, high, n)
    assert np.array_equal(a, b)

@pytest.mark.parametrize("seed1, seed2, key1, key2, low, high, n", [
    (0, 1, "a", "a", 0, 2, 10000),
    (1, 2, "a", "a", 0, 2, 10000),
    (5, 500, "b", "b", 0, 4, 20000),
    (0, 0, "a", "b", 0, 2, 10000),
])
def test_channel_seeds_and_keys_are_independent(seed1, seed2, key1, key2, low, high, n):
    a = rng_from_seed(seed1, key1).integers(low, high, n)
    b = rng_from_seed(seed2, key2).integers(low, high, n)
    assert not np.array_equal(a, b)
    assert abs(np.corrcoef(a, b)[0, 1]) < 0.05



@pytest.mark.parametrize("seed", [0, 5])
@pytest.mark.parametrize("n", [16, 1024])
def test_default_device_is_cpu(seed, n):
    assert SimContext(grid=TimeGrid(1e12, n), root_seed=seed).device == "cpu"


@pytest.mark.parametrize("device", ["cpu", "gpu"])
@pytest.mark.parametrize("keys", [("ch0", "noise"), (3, "pmd")])
def test_device_does_not_change_the_draws(device, keys):
    a = SimContext(grid=TimeGrid(1e12, 64), root_seed=2)
    b = SimContext(grid=TimeGrid(1e12, 64), root_seed=2, device=device)
    assert np.array_equal(a.rng_for(*keys).standard_normal(8), b.rng_for(*keys).standard_normal(8))
