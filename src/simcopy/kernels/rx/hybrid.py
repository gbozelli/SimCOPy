"""Híbrida de 90 graus: mistura do sinal com o oscilador local."""
from __future__ import annotations
import numpy as np

def hybrid_90(signal, lo) -> np.ndarray:
    """Quatro saídas (4, N) da híbrida para `signal` e `lo` (N,), na mesma polarização: 0 e 1 formam
    o par em fase, 2 e 3 o par em quadratura.
    """
    s = np.asarray(signal, dtype=complex)
    l = np.asarray(lo, dtype=complex)
    return 0.5 * np.stack([s + l, s - l, s + 1j * l, s - 1j * l])
