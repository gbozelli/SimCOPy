"""Contexto comum à toda simulação. Constituído pela
grade temporal e seed que gera ruído/aleatoriedade"""

from __future__ import annotations
from dataclasses import dataclass
import hashlib
import numpy as np
from .signal import TimeGrid

def _stable_key(k: int | str) -> int:
    return k if isinstance(k, int) else int.from_bytes(
        hashlib.blake2b(k.encode(), digest_size=4).digest(), "big")

@dataclass(frozen=True)
class SimContext:
    grid: TimeGrid
    root_seed: int
    device: str = "cpu"               # onde rodam os filtros na FFT (simulation.device)

    def rng_for(self, *keys: int | str) -> np.random.Generator:
        """Stream determinístico e independente por (canal, bloco, papel)."""
        return np.random.default_rng(np.random.SeedSequence(
            self.root_seed, spawn_key=tuple(_stable_key(k) for k in keys)))

def rng_from_seed(seed: int, *keys: int | str) -> np.random.Generator:
    """
    Stream que depende só de seed de geração e das chaves, não da seed raiz.
    A seed do canal define os bits e a seed raiz define os ruídos.
    """
    return np.random.default_rng(np.random.SeedSequence(
        seed, spawn_key=tuple(_stable_key(k) for k in keys)))
