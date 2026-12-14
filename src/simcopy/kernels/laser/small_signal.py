"""
Resposta de pequeno sinal do laser de equacoes de taxa.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from ...core.units import Q_ELECTRON
from .rate_equations import RateEquationParams, gain, steady_state

@dataclass(frozen=True)
class SmallSignal:
    carrier_density: float      # N_b [1/m^3]
    photon_density: float       # S_b [1/m^3]
    a_sn: float                 # [1/s]
    a_ns: float                 # [1/s]
    gamma_p: float              # [1/s]
    gamma_n: float              # [1/s]

    @property
    def gamma_r(self) -> float:
        """Taxa de amortecimento das oscilacoes de relaxacao [1/s]."""
        return 0.5 * (self.gamma_p + self.gamma_n)

    @property
    def omega_r_squared(self) -> float:
        """Omega_R^2 [rad^2/s^2]; negativo quando a resposta e superamortecida."""
        return self.a_sn * self.a_ns - 0.25 * (self.gamma_p - self.gamma_n) ** 2

    @property
    def omega_r(self) -> float:
        """Frequencia angular das oscilacoes de relaxacao [rad/s]; nan se superamortecido."""
        w2 = self.omega_r_squared
        return float(np.sqrt(w2)) if w2 > 0 else float("nan")

def linearize(current, p: RateEquationParams) -> SmallSignal:
    """Coeficientes da linearizacao em torno do estacionario em `current` [A]."""
    n, s = steady_state(current, p)
    g = gain(n, s, p)
    dg_dn = p.gain_coefficient * (1.0 - p.gain_compression * s)
    dg_ds = -p.gain_coefficient * (n - p.transparency_density) * p.gain_compression
    return SmallSignal(
        carrier_density=n, photon_density=s,
        a_sn=s * dg_dn,
        a_ns=g + s * dg_ds,
        gamma_p=p.spontaneous_emission_rate / s - s * dg_ds,
        gamma_n=1.0 / p.carrier_lifetime + s * dg_dn)

def modulation_response(frequency, current, p: RateEquationParams):
    """
    dS/dI complexo [1/(m^3 A)] na frequência de modulação.
    Convencao dI ~ exp(+i*omega*t).
    """
    ss = linearize(current, p)
    w = 2.0 * np.pi * np.asarray(frequency, dtype=float)
    a = ss.gamma_p * ss.gamma_n + ss.a_sn * ss.a_ns          # Omega_R^2 + Gamma_R^2
    return (ss.a_sn / (Q_ELECTRON * p.volume)) / (a - w ** 2 + 2j * w * ss.gamma_r)

def normalized_modulation_response(frequency, current, p: RateEquationParams):
    """H(omega) = dS(omega)/dS(0), com H(0) = 1."""
    return modulation_response(frequency, current, p) / modulation_response(0.0, current, p)

def bandwidth_3db(current, p: RateEquationParams) -> float:
    """Frequência em que a amplitude cai pela metade."""
    ss = linearize(current, p)
    a = ss.gamma_p * ss.gamma_n + ss.a_sn * ss.a_ns
    b = a - 2.0 * ss.gamma_r ** 2
    return float(np.sqrt(b + np.sqrt(b ** 2 + 3.0 * a ** 2)) / (2.0 * np.pi))
