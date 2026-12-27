import math
import numba
import numpy as np

def cw_field(n_samples, dt, power, linewidth, freq_offset, rng) -> np.ndarray:
    """
    Modelo de onda contínua.
    Δf é o desvio de frequência óptica, positivo para o azul (convenção no README.md).
    A fase inicial φ(0) é sorteada uniforme em [0, 2π), cada
    amostra seguinte soma um incremento gaussiano de variância 2π·Δν·dt.
    O sorteio é o mesmo de antes; a soma das fases e a exponencial são feitas amostra a amostra
    num laço compilado pelo Numba, e o campo difere só no arredondamento (~10⁻¹⁶).
    """
    phi0 = rng.uniform(0.0, 2 * np.pi)
    dphi = rng.normal(0, np.sqrt(2 * np.pi * linewidth * dt), n_samples - 1)
    return _cw_loop(n_samples, float(phi0), dphi, -2 * np.pi * freq_offset * dt,
                    float(np.sqrt(power)))

@numba.njit(cache=True, nogil=True)
def _cw_loop(n_samples, phi0, dphi, step, amplitude):
    out = np.empty(n_samples, dtype=np.complex128)
    walk = 0.0
    for n in range(n_samples):
        if n > 0:
            walk += dphi[n - 1]
        x = step * n + (phi0 + walk)
        out[n] = complex(amplitude * math.cos(x), amplitude * math.sin(x))
    return out
