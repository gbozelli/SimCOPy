import numpy as np

def cw_field(n_samples, dt, power, linewidth, freq_offset, rng) -> np.ndarray:
    """
    Modelo de onda contínua.
    Δf é o desvio de frequência óptica, positivo para o azul (convenção no README.md).
    A fase inicial φ(0) é sorteada uniforme em [0, 2π), cada
    amostra seguinte soma um incremento gaussiano de variância 2π·Δν·dt.
    """
    phi0 = rng.uniform(0.0, 2 * np.pi)
    dphi = rng.normal(0, np.sqrt(2 * np.pi * linewidth * dt), n_samples - 1)
    phi = phi0 + np.concatenate(([0.0], np.cumsum(dphi)))
    cw_wave = np.sqrt(power) * np.exp(1j * (-2 * np.pi * freq_offset * dt * np.arange(n_samples) + phi))
    return cw_wave
