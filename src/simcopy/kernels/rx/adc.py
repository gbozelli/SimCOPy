"""Conversor analógico-digital: amostragem e quantização."""
from __future__ import annotations
import numpy as np

def quantize(x, bits: int, full_scale: float) -> np.ndarray:
    """Quantiza um sinal real em 2^bits níveis uniformes entre −full_scale e +full_scale, com
    ceifamento.
    """
    if bits < 1:
        raise ValueError(f"bits = {bits}: o quantizador pede pelo menos 1 bit")
    levels = 2 ** int(bits)
    step = 2.0 * full_scale / levels
    index = np.clip(np.floor(np.asarray(x, dtype=float) / step), -levels // 2, levels // 2 - 1)
    return (index + 0.5) * step

def sample_and_quantize(signal, decimation: int, bits: int | None, full_scale_rms: float,
                        offset: int = 0) -> np.ndarray:
    """Amostra um sinal (n_pol, N) a cada `decimation` amostras, a partir de `offset`, e quantiza a
    parte real e a imaginária em separado, com fundo de escala `full_scale_rms` vezes o rms de cada
    uma. `bits` None ou 0: sem quantização.
    """
    x = np.atleast_2d(np.asarray(signal, dtype=complex))[:, offset::int(decimation)]
    if not bits:
        return x.copy()
    out = np.empty_like(x)
    for p, row in enumerate(x):
        parts = []
        for part in (row.real, row.imag):
            rms = np.sqrt(np.mean(part ** 2))
            parts.append(quantize(part, bits, full_scale_rms * rms) if rms > 0 else part)
        out[p] = parts[0] + 1j * parts[1]
    return out
