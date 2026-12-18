"""Demapeamento do receptor coerente: símbolos -> bits."""
from __future__ import annotations
from dataclasses import dataclass, replace
from typing import ClassVar
import numpy as np
from ...core.context import SimContext
from ...core.signals import Bits, DigitalSignal, SignalError
from ...kernels.common.mapping import BITS_PER_SYMBOL, demap

@dataclass(frozen=True)
class Demapper:
    """Símbolos (uma amostra por símbolo, já na escala da constelação) -> bits, pela decisão dura
    do ponto mais próximo. É o fim do receptor coerente. No IMDD a decisão depende do limiar, que
    sai da medida, e não há demapeador.
    """
    modulation: str
    id: str = "rx.demapper"
    output_unit: ClassVar[str | None] = None

    def __call__(self, x: DigitalSignal, ctx: SimContext) -> Bits:
        if self.modulation not in BITS_PER_SYMBOL:
            raise SignalError(f"{self.id}: formato {self.modulation!r}; o demapeador e do "
                              f"coerente: {sorted(BITS_PER_SYMBOL)}.")
        if x.samples_per_symbol != 1:
            raise SignalError(f"{self.id}: espera um simbolo por amostra; chegaram "
                              f"{x.samples_per_symbol} amostras por simbolo.")
        data = np.array([demap(row, self.modulation) for row in x.samples], dtype=np.uint8)
        return Bits(data=data, geometry=replace(x.geometry,
                                                bits_per_symbol=BITS_PER_SYMBOL[self.modulation]))
