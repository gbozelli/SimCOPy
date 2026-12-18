"""Acionamento elétrico do transmissor IMDD: níveis -> NRZ -> filtro."""

from __future__ import annotations
from dataclasses import dataclass, replace
from typing import ClassVar
from ...config.components import ElectricalFilterConfig
from ...core.context import SimContext
from ...core.grid import samples_per_symbol
from ...core.signals import DigitalSignal, Domain, SignalError, Waveform
from ...kernels.tx.driver import nrz
from ...kernels.common.filters import apply_response, lowpass_response

@dataclass(frozen=True)
class NRZDriver:
    """Níveis em [0, 1] (saída do Mapper) -> sinal elétrico na grade da simulação, OOK ou PAM4.
    Sem `filter`, NRZ ideal."""
    symbol_rate: float
    filter: ElectricalFilterConfig | None = None
    channel_id: int | None = None
    id: str = "tx.driver"
    output_unit: ClassVar[str] = "adimensional"

    def __call__(self, symbols: DigitalSignal, ctx: SimContext) -> Waveform:
        g = symbols.geometry
        if g.n_pol != 1 or g.samples_per_symbol != 1:
            raise SignalError(f"{self.id}: espera os niveis de uma polarizacao, um por simbolo "
                              f"(tx.mapper); chegaram n_pol = {g.n_pol} e "
                              f"{g.samples_per_symbol} amostras por simbolo.")
        grid = ctx.grid
        g = replace(g, samples_per_symbol=samples_per_symbol(grid.sampling_rate, self.symbol_rate))
        x = nrz(symbols.samples[0].real, g.samples_per_symbol, grid.n_samples)
        if self.filter is not None:
            f = self.filter
            x = apply_response(x, lowpass_response(grid.freq, f.bandwidth_factor * self.symbol_rate,
                                                   f.filter_type, f.filter_order))
        return Waveform(samples=x.astype(complex)[None, :], grid=grid, domain=Domain.ELECTRICAL,
                        geometry=g, channel_id=self.channel_id)
