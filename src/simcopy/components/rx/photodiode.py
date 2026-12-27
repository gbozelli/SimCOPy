"""Fotodetector p-i-n do receptor IMDD."""
from __future__ import annotations
from dataclasses import dataclass
from typing import ClassVar
from ...config.components import PhotodiodeConfig
from ...core.context import SimContext
from ...core.signal import Domain, Signal
from ...kernels.common.filters import apply_response, lowpass_response
from ...kernels.rx.photodiode import photocurrent, receiver_noise

@dataclass(frozen=True)
class Photodiode:
    """Campo óptico -> corrente [A] com ruído de disparo e térmico, filtrada."""
    photodiode: PhotodiodeConfig
    symbol_rate: float
    id: str                           # chave do sorteio do ruído
    output_unit: ClassVar[str] = "A"

    def __call__(self, x: Signal, ctx: SimContext) -> Signal:
        x.require(Domain.OPTICAL, self.id)
        c = self.photodiode
        grid = x.grid
        i = photocurrent(x.samples, c.responsivity, c.dark_current)
        noise = receiver_noise(i, grid.sampling_rate, ctx.rng_for(self.id, "noise"),
                               thermal=c.thermal_noise_density, shot=c.shot_noise)
        h = lowpass_response(grid.freq, c.bandwidth_factor * self.symbol_rate,
                             c.filter_type, c.filter_order)
        out = apply_response(i + noise, h, ctx.device)
        return Signal(samples=out.astype(complex)[None, :], grid=grid, domain=Domain.ELECTRICAL,
                      geometry=x.geometry, symbol_rate=self.symbol_rate, channel_id=x.channel_id)
