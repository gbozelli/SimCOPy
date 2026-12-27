"""
FFT da fibra no processador.

- "numpy": a do numpy em precisão dupla e a do scipy em precisão simples (a do numpy calcula em
  dupla). Com threads > 1, cada polarização vai numa thread; o resultado é o mesmo, bit a bit.
- "mkl": a do Intel MKL (pacote mkl_fft, opcional), que usa os núcleos por conta própria. O
  resultado difere do numpy no arredondamento (~1e-15 em dupla).

O mkl_fft só é importado quando é pedido. Instalação:
    pip install mkl_fft
"""

from __future__ import annotations
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import scipy.fft

BACKENDS = ("numpy", "mkl")
INSTALL_MKL = "pip install mkl_fft"

def _import_mkl():
    try:
        import mkl_fft
    except ImportError as e:
        raise ImportError(f"fft = 'mkl' pede o mkl_fft: {INSTALL_MKL}") from e
    return mkl_fft

class CpuFFT:
    """fft e ifft no último eixo, com a mesma chamada do numpy: fft(x, axis=-1)."""

    def __init__(self, backend: str = "numpy", precision: str = "double", threads: int = 1):
        if backend not in BACKENDS:
            raise ValueError(f"fft = {backend!r}; use {list(BACKENDS)}")
        if threads < 1:
            raise ValueError(f"threads = {threads}: use 1 ou mais")
        self._pool = None
        if backend == "mkl":
            mkl_fft = _import_mkl()
            self._fft, self._ifft = mkl_fft.fft, mkl_fft.ifft
            return
        module = np.fft if precision == "double" else scipy.fft
        self._fft, self._ifft = module.fft, module.ifft
        if threads > 1:
            self._pool = ThreadPoolExecutor(max_workers=threads)

    def _apply(self, f, x, axis):
        if self._pool is None or x.ndim != 2 or x.shape[0] < 2 or axis not in (-1, 1):
            return f(x, axis=axis)
        return np.stack(list(self._pool.map(f, x)))

    def fft(self, x, axis=-1):
        return self._apply(self._fft, x, axis)

    def ifft(self, x, axis=-1):
        return self._apply(self._ifft, x, axis)

    def close(self):
        if self._pool is not None:
            self._pool.shutdown()
            self._pool = None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
