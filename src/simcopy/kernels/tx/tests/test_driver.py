import numpy as np
import pytest
from simcopy.kernels.tx.driver import nrz

@pytest.mark.parametrize("levels", [[0.0, 1.0, 0.5], [1.0], [0.2, 0.2, 0.9, 0.0]])
@pytest.mark.parametrize("sps", [1, 4, 16])
def test_nrz_repeats_each_level(levels, sps):
    assert np.array_equal(nrz(levels, sps), np.repeat(levels, sps))

@pytest.mark.parametrize("extra", [0, 1, 37])
@pytest.mark.parametrize("sps", [2, 8])
def test_nrz_pads_with_last_level(extra, sps):
    levels = [0.0, 1.0, 0.25]
    x = nrz(levels, sps, len(levels) * sps + extra)
    assert x.size == len(levels) * sps + extra
    assert np.array_equal(x[:len(levels) * sps], np.repeat(levels, sps))
    assert np.all(x[len(levels) * sps:] == 0.25)

@pytest.mark.parametrize("sps", [2, 8])
def test_nrz_refuses_short_window(sps):
    with pytest.raises(ValueError):
        nrz([0.0, 1.0, 0.0], sps, 3 * sps - 1)
