"""Híbrida de 90 graus: mistura do sinal com o oscilador local."""
from __future__ import annotations
import numba
import numpy as np

def hybrid_90(signal, lo) -> np.ndarray:
    """Quatro saídas (4, N) da híbrida para `signal` e `lo` (N,), na mesma polarização: 0 e 1 formam
    o par em fase, 2 e 3 o par em quadratura.
    """
    s = np.asarray(signal, dtype=complex)
    l = np.asarray(lo, dtype=complex)
    return 0.5 * np.stack([s + l, s - l, s + 1j * l, s - 1j * l])

def hybrid_photocurrents(signal, lo, responsivity, dark_current=0.0) -> np.ndarray:
    """
    Correntes (4, N) dos fotodiodos nas quatro saídas da híbrida: R·|saída|² + I_d, o mesmo que
    `photocurrent` em cada saída de `hybrid_90`. A conta é feita amostra a amostra num laço
    compilado pelo Numba, sem guardar as saídas ópticas; o resultado difere só no
    arredondamento (~10⁻¹⁶).
    """
    s = np.ascontiguousarray(np.asarray(signal, dtype=complex).ravel())
    l = np.ascontiguousarray(np.asarray(lo, dtype=complex).ravel())
    if s.shape != l.shape:
        raise ValueError(f"sinal com {s.size} amostras e oscilador local com {l.size}")
    return _currents_loop(s, l, float(responsivity), float(dark_current))

@numba.njit(cache=True, nogil=True)
def _currents_loop(s, l, responsivity, dark_current):
    out = np.empty((4, s.shape[0]))
    for n in range(s.shape[0]):
        a, b = s[n], l[n]
        ports = (0.5 * (a + b), 0.5 * (a - b), 0.5 * (a + 1j * b), 0.5 * (a - 1j * b))
        for k in range(4):
            p = ports[k]
            out[k, n] = responsivity * (p.real * p.real + p.imag * p.imag) + dark_current
    return out
