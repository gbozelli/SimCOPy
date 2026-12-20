"""
Multiplexador e demultiplexador WDM.
"""
from __future__ import annotations
from dataclasses import dataclass, field
from typing import ClassVar
import numpy as np
from ...config.components import OpticalFilterConfig
from ...config.link import MuxConfig
from ...core.context import SimContext
from ...core.signal import Domain, Signal, SignalError, SignalGeometry
from ...kernels.link.wdm import apply_optical_filter, bandpass_response, frequency_shift

def _response(x: Signal, center: float, f: OpticalFilterConfig) -> np.ndarray:
    return bandpass_response(x.grid.optical_frequency, center, f.bandwidth, f.filter_type,
                             f.filter_order or 1)

@dataclass(frozen=True)
class Multiplexer:
    """
    A geometria da saída e a do primeiro canal.
    O campo agregado nao tem uma geometria própria.
    """
    offsets: tuple[float, ...]
    mux: MuxConfig = field(default_factory=MuxConfig)
    id: str = "mux"
    output_unit: ClassVar[str] = "sqrt(W)"

    def __call__(self, xs: list[Signal], ctx: SimContext) -> Signal:
        if len(xs) != len(self.offsets):
            raise SignalError(f"{self.id}: {len(xs)} entradas para {len(self.offsets)} desvios.")
        grids = {x.grid for x in xs}
        if len(grids) > 1:
            raise SignalError(f"{self.id}: as entradas chegaram em grades diferentes: {grids}.")
        time = xs[0].grid.time
        total = np.zeros((2, xs[0].grid.n_samples), dtype=complex)
        for k, (x, offset) in enumerate(zip(xs, self.offsets)):
            x.require(Domain.OPTICAL, self.id)
            if abs(x.reference_offset - offset) > 1e-6 * max(1.0, abs(offset)):
                raise SignalError(f"{self.id}: entrada {k} chegou com reference_offset = "
                                  f"{x.reference_offset / 1e9:.3f} GHz, e "
                                  f"o canal esta em {offset / 1e9:.3f} GHz na grade.")
            s = x.samples if x.n_pol == 2 else np.vstack([x.samples, np.zeros_like(x.samples)])
            s = frequency_shift(s, offset, time)
            if self.mux.optical_filter is not None:
                s = apply_optical_filter(s, _response(x, offset, self.mux.optical_filter),
                                         ctx.device)
            total += s
        total *= 10.0 ** (-self.mux.insertion_loss_db / 20.0)
        return Signal(samples=total, grid=xs[0].grid, domain=Domain.OPTICAL,
                      geometry=xs[0].geometry, reference_offset=0.0, channel_id=None)

@dataclass(frozen=True)
class Demultiplexer:
    """
    Filtro óptico passa-banda centrado na frequência do canal.
    Aplicado via FFT em cada polarização.
    A saida volta a ter o canal (channel_id) e a geometria dele; o canal fica na sua
    posicao, entao reference_offset continua 0.
    """
    filter: OpticalFilterConfig
    center: float                     # desvio do canal [Hz], positivo = azul
    channel_id: int | None = None
    geometry: SignalGeometry | None = None
    id: str = "rx.demux"
    output_unit: ClassVar[str] = "sqrt(W)"

    def __call__(self, x: Signal, ctx: SimContext) -> Signal:
        x.require(Domain.OPTICAL, self.id)
        samples = apply_optical_filter(x.samples, _response(x, self.center, self.filter),
                                       ctx.device)
        return Signal(samples=samples,
                      grid=x.grid, domain=Domain.OPTICAL, geometry=self.geometry or x.geometry,
                      reference_offset=x.reference_offset, channel_id=self.channel_id)
