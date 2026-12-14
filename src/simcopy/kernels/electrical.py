"""Sinal elétrico do transmissor IMDD."""
from __future__ import annotations
import numpy as np

def pam_drive_levels(bits, bits_per_symbol: int) -> np.ndarray:
    """Níveis em [0, 1] de um PAM de 2^bits_per_symbol níveis igualmente espaçados, escolhidos pelo
    código de Gray (PAM4: 00, 01, 11, 10, do mais baixo ao mais alto).
    """
    from .mapping import gray_to_index
    k = int(bits_per_symbol)
    b = np.asarray(bits).astype(int)
    if k == 1:
        return b.astype(float)
    if b.size % k:
        raise ValueError(f"{b.size} bits nao formam simbolos de {k} bits")
    return gray_to_index(b.reshape(-1, k)) / (2.0 ** k - 1.0)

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
