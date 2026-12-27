import numpy as np
import pytest
from simcopy.kernels.rx.hybrid import hybrid_90, hybrid_photocurrents
from simcopy.kernels.rx.photodiode import photocurrent


def _complex(n, seed, scale=1.0):
    rng = np.random.default_rng(seed)
    return scale * (rng.standard_normal(n) + 1j * rng.standard_normal(n))

@pytest.mark.parametrize("seed", [0, 1, 2])
@pytest.mark.parametrize("lo_scale", [1e-3, 1.0, 30.0])
def test_balanced_pairs_give_signal_times_conjugate_lo(seed, lo_scale):
    s, lo = _complex(256, seed), _complex(256, seed + 10, lo_scale)
    p = np.abs(hybrid_90(s, lo))**2
    assert p[0] - p[1] == pytest.approx(np.real(s * np.conj(lo)), abs=1e-12 * (1 + lo_scale**2))
    assert p[2] - p[3] == pytest.approx(np.imag(s * np.conj(lo)), abs=1e-12 * (1 + lo_scale**2))

@pytest.mark.parametrize("seed", [0, 3])
@pytest.mark.parametrize("lo_scale", [0.1, 1.0, 10.0])
def test_hybrid_is_lossless(seed, lo_scale):
    s, lo = _complex(128, seed), _complex(128, seed + 1, lo_scale)
    out = hybrid_90(s, lo)
    assert out.shape == (4, 128)
    assert np.sum(np.abs(out)**2, axis=0) == pytest.approx(np.abs(s)**2 + np.abs(lo)**2, rel=1e-12)

@pytest.mark.parametrize("df", [1e9, -2.5e9, 300e6])
def test_lo_offset_rotates_constellation(df):
    t = np.arange(512) / 64e9
    s = np.full(512, 1 + 0.5j)
    lo = np.exp(-2j * np.pi * df * t)
    p = np.abs(hybrid_90(s, lo))**2
    iq = (p[0] - p[1]) + 1j * (p[2] - p[3])
    assert iq == pytest.approx(s * np.exp(2j * np.pi * df * t), abs=1e-12)

@pytest.mark.parametrize("seed", [4, 5])
def test_each_output_has_a_quarter_of_each_input(seed):
    s, lo = _complex(64, seed), _complex(64, seed + 1)
    zero = np.zeros(64)
    assert np.abs(hybrid_90(s, zero))**2 == pytest.approx(np.tile(np.abs(s)**2 / 4, (4, 1)), rel=1e-12)
    assert np.abs(hybrid_90(zero, lo))**2 == pytest.approx(np.tile(np.abs(lo)**2 / 4, (4, 1)), rel=1e-12)



@pytest.mark.parametrize("responsivity", [0.7, 1.0])
@pytest.mark.parametrize("dark", [0.0, 10e-9])
@pytest.mark.parametrize("n", [1, 999, 2**14])
@pytest.mark.parametrize("seed", [0, 1])
def test_photocurrents_match_each_port_on_a_photodiode(responsivity, dark, n, seed):
    s, lo = _complex(n, seed, 1e-2), _complex(n, seed + 10, 1e-1)
    expected = np.array([photocurrent(p[None, :], responsivity, dark)
                         for p in hybrid_90(s, lo)])
    got = hybrid_photocurrents(s, lo, responsivity, dark)
    assert got.shape == (4, n)
    assert got == pytest.approx(expected, rel=1e-14, abs=0)


@pytest.mark.parametrize("n_signal, n_lo", [(10, 11), (1, 2), (128, 64)])
@pytest.mark.parametrize("dark", [0.0, 1e-9])
def test_photocurrents_refuse_different_lengths(n_signal, n_lo, dark):
    with pytest.raises(ValueError, match="amostras"):
        hybrid_photocurrents(_complex(n_signal, 0), _complex(n_lo, 1), 1.0, dark)
