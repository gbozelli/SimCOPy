"""Divisor e combinador de feixe por polarização."""
from __future__ import annotations
from dataclasses import dataclass
from typing import ClassVar
import numpy as np
from ...config.components import PolarizationBeamConfig
from ...core.context import SimContext
from ...core.signal import Domain, Signal, SignalError
from ...kernels.link.polarization import combine, split

def _field(x: Signal, who: str) -> np.ndarray:
    x.require(Domain.OPTICAL, who)
    if x.n_pol != 2:
        raise SignalError(f"{who}: espera o campo nas duas polarizacoes (2, N).")
    return x.samples

@dataclass(frozen=True)
class PolarizationBeamSplitter:
    """Campo (2, N) em X e Y -> as duas portas (2, N), nos eixos do PBS. O padrão é ideal: as
    portas são X e Y, sem perda e sem diafonia."""
    pbs: PolarizationBeamConfig
    id: str = "rx.pbs"
    output_unit: ClassVar[str] = "sqrt(W)"

    def __call__(self, x: Signal, ctx: SimContext) -> Signal:
        c = self.pbs
        return x.with_samples(split(_field(x, self.id), np.deg2rad(c.angle_deg),
                                    c.extinction_ratio_db, c.insertion_loss_db))

@dataclass(frozen=True)
class PolarizationBeamCombiner:
    """As duas portas (2, N), uma por modulador IQ -> campo (2, N) em X e Y. O padrão é ideal."""
    pbc: PolarizationBeamConfig
    id: str = "tx.pbc"
    output_unit: ClassVar[str] = "sqrt(W)"

    def __call__(self, x: Signal, ctx: SimContext) -> Signal:
        c = self.pbc
        return x.with_samples(combine(_field(x, self.id), np.deg2rad(c.angle_deg),
                                      c.extinction_ratio_db, c.insertion_loss_db))
