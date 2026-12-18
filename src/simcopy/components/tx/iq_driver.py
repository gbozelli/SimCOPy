"""Acionamento elétrico do transmissor coerente: símbolos -> I(t) + i·Q(t)."""
from __future__ import annotations
from dataclasses import dataclass, replace
from typing import ClassVar
import numpy as np
from ...core.context import SimContext
from ...core.grid import samples_per_symbol
from ...core.signals import DigitalSignal, Domain, SignalError, Waveform
from ...kernels.tx.pulse_shaping import (raised_cosine_response, root_raised_cosine_response,
                                         shape_pulses)

PULSES = {"raised_cosine": raised_cosine_response,
          "root_raised_cosine": root_raised_cosine_response}

@dataclass(frozen=True)
class NyquistDriver:
    """Símbolos (saída do Mapper) -> sinal elétrico complexo I + i·Q, adimensional, uma linha por
    polarização.
    `pulse`: "raised_cosine" ou "root_raised_cosine".
    """
    symbol_rate: float
    rolloff: float
    pulse: str
    channel_id: int | None = None
    id: str = "tx.driver"
    output_unit: ClassVar[str] = "adimensional"

    def __call__(self, symbols: DigitalSignal, ctx: SimContext) -> Waveform:
        if self.pulse not in PULSES:
            raise SignalError(f"{self.id}: pulso {self.pulse!r}; disponiveis: {sorted(PULSES)}.")
        if symbols.samples_per_symbol != 1:
            raise SignalError(f"{self.id}: espera um simbolo por amostra (tx.mapper); chegaram "
                              f"{symbols.samples_per_symbol}.")
        grid = ctx.grid
        g = replace(symbols.geometry,
                    samples_per_symbol=samples_per_symbol(grid.sampling_rate, self.symbol_rate))
        if g.n_samples != grid.n_samples:
            raise SignalError(f"{self.id}: a janela tem {grid.n_samples} amostras e os "
                              f"{g.n_symbols} simbolos ocupam {g.n_samples}. O pulso de Nyquist "
                              f"pede um numero inteiro de simbolos na janela.")
        h = PULSES[self.pulse](grid.freq, self.symbol_rate, self.rolloff)
        x = np.array([shape_pulses(row, g.samples_per_symbol, h) for row in symbols.samples])
        return Waveform(samples=x, grid=grid, domain=Domain.ELECTRICAL, geometry=g,
                        channel_id=self.channel_id)
