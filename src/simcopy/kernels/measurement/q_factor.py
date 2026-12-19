"""Fator Q e BER de uma decisão entre dois níveis com ruído gaussiano [Agrawal, Eqs. 4.6.6 a 4.6.11]."""
from __future__ import annotations
import numpy as np
from scipy.special import erfc

def ber_from_q(q):
    """BER = (1/2)·erfc(Q/√2)."""
    return 0.5 * erfc(np.asarray(q, dtype=float) / np.sqrt(2.0))

def optimal_threshold(level_one, level_zero, sigma_one, sigma_zero):
    """
    Limiar que iguala as duas caudas gaussianas (Agrawal, Eq. 4.6.6). É o mínimo da BER só
    aproximadamente: com σ1 ≠ σ0, o ótimo exato tem um termo em ln(σ1/σ0), que pouco pesa
    com Q alto. Se um nível não tem ruído, o limiar cairia em cima dele, e fica no meio.
    """
    if min(sigma_one, sigma_zero) <= 1e-9 * max(sigma_one, sigma_zero, 0.0) or \
            sigma_one + sigma_zero == 0.0:
        return 0.5 * (level_one + level_zero)
    return (sigma_zero * level_one + sigma_one * level_zero) / (sigma_one + sigma_zero)

def level_statistics(samples, bits):
    """(I1, I0, s1, s0): média e desvio das amostras dos bits 1 e dos bits 0."""
    s = np.asarray(samples, dtype=float)
    b = np.asarray(bits).astype(bool)
    return s[b].mean(), s[~b].mean(), s[b].std(), s[~b].std()

def q_factor(level_one, level_zero, sigma_one, sigma_zero):
    """Q = (I1 − I0)/(s1 + s0); infinito sem ruído."""
    total = sigma_one + sigma_zero
    return np.inf if total == 0.0 else (level_one - level_zero) / total
