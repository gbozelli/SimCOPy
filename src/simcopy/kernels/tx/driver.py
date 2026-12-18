"""Sinal elétrico do transmissor IMDD."""
from __future__ import annotations
import numpy as np

def nrz(levels, samples_per_symbol: int, n_samples: int | None = None) -> np.ndarray:
    """Forma de onda NRZ: cada nível repetido `samples_per_symbol` vezes. Com `n_samples` maior, o
    último nível é mantido até o fim.
    """
    x = np.repeat(np.asarray(levels, dtype=float), samples_per_symbol)
    if n_samples is None or n_samples == x.size:
        return x
    if n_samples < x.size:
        raise ValueError(f"{x.size} amostras de simbolos nao cabem em {n_samples}")
    return np.concatenate([x, np.full(n_samples - x.size, x[-1])])
