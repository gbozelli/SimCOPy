"""Conversor analógico-digital: amostragem e quantização."""
from __future__ import annotations
import numpy as np
from ...core.device import array_module, to_host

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

def resample(signal, n_out: int, device: str = "cpu") -> np.ndarray:
    """Reamostra um sinal (n_pol, N) para `n_out` amostras na mesma janela, pela FFT: o espectro
    é cortado (ou completado com zeros) na metade da taxa menor. A primeira amostra fica no mesmo
    instante. Vale para um sinal limitado em banda abaixo da metade da taxa de saída. Com
    device = "gpu", as FFTs rodam na placa, e o resultado volta para o processador.
    """
    xp = array_module(device)
    x = xp.atleast_2d(xp.asarray(signal, dtype=complex))
    n = x.shape[1]
    spectrum = xp.fft.fft(x, axis=1)
    kept = min(n, int(n_out))
    positive = (kept + 1) // 2
    negative = kept - positive
    out = xp.zeros((x.shape[0], int(n_out)), dtype=complex)
    out[:, :positive] = spectrum[:, :positive]
    if negative:
        out[:, -negative:] = spectrum[:, -negative:]
    return to_host(xp.fft.ifft(out, axis=1) * (int(n_out) / n))

