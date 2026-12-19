"""Constantes fisicas e conversoes"""

from __future__ import annotations
import numpy as np
from scipy import constants

C_LIGHT: float = constants.c
H_PLANCK: float = constants.h
K_BOLTZMANN: float = constants.k
Q_ELECTRON: float = constants.e

def db_to_lin(x): 
    return 10.0 ** (x / 10.0)

def lin_to_db(x): 
    return 10.0 * np.log10(x)

def dbm_to_w(x):  
    return 10.0 ** ((x - 30.0) / 10.0)

def w_to_dbm(x):  
    return 10.0 * np.log10(x) + 30.0

# DGD de Maxwell: o médio é √(8/(3π)) ≈ 0,921 do rms
PMD_MEAN_TO_RMS = np.sqrt(3.0 * np.pi / 8.0)

def pmd_ps_sqrt_km_to_si(coefficient):
    """Coeficiente de PMD de ps/√km para s/√m: 1 ps/√km = 1e-12/√1000 s/√m."""
    return coefficient * 1e-12 / np.sqrt(1e3)

def pmd_mean_to_rms(coefficient):
    """Coeficiente de PMD pelo DGD médio (folhas de dados, BIFROST) -> pelo DGD rms, a
    convenção do simcopy (DGD rms = D·√L)."""
    return coefficient * PMD_MEAN_TO_RMS

def pmd_rms_to_mean(coefficient):
    """Coeficiente de PMD pelo DGD rms (simcopy) -> pelo DGD médio."""
    return coefficient / PMD_MEAN_TO_RMS

def db_per_m_to_np_per_m(a):
    """Atenuação de dB/m para Np/m, como coeficiente de potência: P(z) = P(0)·exp(−α·z), com
    α = a·ln10/10. O coeficiente de amplitude é a metade."""
    return a / (10.0 / np.log(10.0))

def wavelength_to_frequency(lam): 
    return C_LIGHT / lam

def frequency_to_wavelength(f):   
    return C_LIGHT / f

def beta2_from_dispersion(D, wavelength):
    return -D * wavelength**2 / (2.0 * np.pi * C_LIGHT)

def beta3_from_dispersion(D, slope, wavelength):
    return (slope + 2.0 * D / wavelength) * (wavelength**2 / (2.0 * np.pi * C_LIGHT)) ** 2

def gamma_from_n2(n2, effective_area, wavelength):
    return 2.0 * np.pi * n2 / (wavelength * effective_area)

def effective_length(length, attenuation_db_per_m):
    a = db_per_m_to_np_per_m(attenuation_db_per_m)
    return length if a == 0.0 else (1.0 - np.exp(-a * length)) / a

def number_to_density(x, volume):
    """Número de partículas (elétrons ou fótons) -> densidade [1/m^3]."""
    return x / volume

def density_to_number(x, volume):
    """Densidade [1/m^3] -> número de partículas."""
    return x * volume

def gain_coefficient_from_number_form(gain_number_form, volume):
    """G_N da forma em número [1/s] -> Gamma*v_g*sigma_g da forma em densidade [m^3/s]."""
    return gain_number_form * volume

def facet_power(photon_density, volume, group_velocity, mirror_loss, photon_energy):
    """Potência emitida por faceta [W]: P_e = (1/2)*v_g*alpha_mir*h*f*S*V."""
    return 0.5 * group_velocity * mirror_loss * photon_energy * photon_density * volume
