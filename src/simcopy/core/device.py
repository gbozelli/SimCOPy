"""
Onde rodam a propagação na fibra e os filtros na FFT: no processador (numpy) ou na GPU (CuPy).

O CuPy é opcional: só é importado quando a GPU é pedida. Instalação:
    pip install "cupy-cuda12x[ctk]"
"""

from __future__ import annotations
import importlib.util
import os
import sys
import numpy as np

DEVICES = ("cpu", "gpu")
INSTALL = 'pip install "cupy-cuda12x[ctk]"'

class DeviceError(RuntimeError):
    """A GPU foi pedida, mas não dá para usá-la."""

def _short_path(path: str) -> str:
    """Caminho curto do Windows (8.3), que não tem acentos."""
    import ctypes
    buffer = ctypes.create_unicode_buffer(1024)
    n = ctypes.windll.kernel32.GetShortPathNameW(path, buffer, len(buffer))
    return buffer.value if 0 < n < len(buffer) else path

def _import_cupy():
    """
    Importa o CuPy. O compilador de kernels da GPU (NVRTC) não abre os cabeçalhos do CuPy num
    caminho com acentos ('Área de Trabalho', por exemplo). No Windows, se a pasta do CuPy tem
    acentos, ela entra no sys.path pelo caminho curto antes do import.
    """
    if "cupy" not in sys.modules:
        spec = importlib.util.find_spec("cupy")
        if spec is None or spec.origin is None:
            raise DeviceError(f"device = 'gpu' pede o CuPy: {INSTALL}")
        site = os.path.dirname(os.path.dirname(spec.origin))
        if os.name == "nt" and not site.isascii():
            short = _short_path(site)
            if short.isascii():
                sys.path.insert(0, short)
    try:
        import cupy
    except Exception as e:
        raise DeviceError(f"device = 'gpu', mas o CuPy não carregou ({e}). {INSTALL}") from e
    folder = os.path.dirname(cupy.__file__)
    if not folder.isascii():
        raise DeviceError(f"o CuPy está num caminho com acentos ({folder}), e o compilador da "
                          f"GPU não acha os cabeçalhos dele. Use um ambiente num caminho sem "
                          f"acentos, ou peça a GPU antes de importar o CuPy.")
    return cupy

def array_module(device: str):
    """numpy para "cpu", cupy para "gpu"."""
    if device == "cpu":
        return np
    if device != "gpu":
        raise ValueError(f"device = {device!r}; use {list(DEVICES)}")
    cupy = _import_cupy()
    try:
        n = cupy.cuda.runtime.getDeviceCount()
    except Exception as e:
        raise DeviceError(f"device = 'gpu', mas o CUDA não achou uma GPU: {e}") from e
    if n == 0:
        raise DeviceError("device = 'gpu', mas não há GPU CUDA nesta máquina.")
    return cupy

def gpu_available() -> bool:
    try:
        array_module("gpu")
    except DeviceError:
        return False
    return True

def to_host(x) -> np.ndarray:
    """Traz um array da GPU para a memória do processador (um array do numpy passa igual)."""
    return x if isinstance(x, np.ndarray) else x.get()

def filter_in_frequency(x, response, device: str = "cpu", axis: int = -1) -> np.ndarray:
    """
    ifft(fft(x)·H) ao longo de `axis`, com H no eixo da FFT. Na GPU, x e H vão para a placa, e
    o resultado volta para o processador: quem chama não vê o CuPy. No processador, a conta é
    a mesma de antes, com a FFT do numpy.
    """
    if device == "cpu":
        return np.fft.ifft(np.fft.fft(x, axis=axis) * response, axis=axis)
    xp = array_module(device)
    spectrum = xp.fft.fft(xp.asarray(x), axis=axis)
    spectrum *= xp.asarray(response)
    return to_host(xp.fft.ifft(spectrum, axis=axis))
