"""Mapeamento do transmissor: bits -> símbolos."""
from __future__ import annotations
from dataclasses import dataclass, replace
from typing import ClassVar
import numpy as np
from ...core.context import SimContext
from ...core.signals import Bits, DigitalSignal, SignalError
from ...kernels.common.mapping import (BITS_PER_SYMBOL, PAM_BITS_PER_SYMBOL, map_bits,
                                       pam_drive_levels)

FORMATS = {**PAM_BITS_PER_SYMBOL, **BITS_PER_SYMBOL}

@dataclass(frozen=True)
class Mapper:
    """Bits -> símbolos, um `DigitalSignal` a uma amostra por símbolo, uma linha por polarização.
    No IMDD (OOK, PAM4), os níveis do PAM entre 0 e 1; no coerente, os pontos da constelação. Os
    dois pelo código de Gray ('kernels/common/mapping.py').
    """
    modulation: str
    symbol_rate: float
    channel_id: int | None = None
    id: str = "tx.mapper"
    output_unit: ClassVar[str] = "adimensional"

    def __call__(self, bits: Bits, ctx: SimContext) -> DigitalSignal:
        g = bits.geometry
        if self.modulation not in FORMATS:
            raise SignalError(f"{self.id}: formato {self.modulation!r} sem mapeamento; "
                              f"disponiveis: {sorted(FORMATS)}.")
        k = FORMATS[self.modulation]
        if g.bits_per_symbol != k:
            raise SignalError(f"{self.id}: {self.modulation} pede {k} bit(s) por simbolo; a "
                              f"geometria tem {g.bits_per_symbol}.")
        if self.modulation in PAM_BITS_PER_SYMBOL:
            rows = [pam_drive_levels(row, k) for row in bits.data]
        else:
            rows = [map_bits(row, self.modulation) for row in bits.data]
        return DigitalSignal(samples=np.array(rows, dtype=complex), symbol_rate=self.symbol_rate,
                             geometry=replace(g, samples_per_symbol=1), channel_id=self.channel_id)
