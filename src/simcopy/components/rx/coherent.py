"""Receptor coerente: oscilador local travado, híbrida de 90 graus e detecção balanceada."""
from __future__ import annotations
from dataclasses import dataclass, replace
from typing import ClassVar
import numpy as np
from ...config.components import PhotodiodeConfig
from ...core.context import SimContext
from ...core.signal import Domain, Signal, SignalError
from ...kernels.rx.hybrid import hybrid_photocurrents
from ...kernels.common.filters import apply_response, lowpass_response
from ...kernels.rx.photodiode import receiver_noise
from ...kernels.link.wdm import frequency_shift

@dataclass(frozen=True)
class LockedLocalOscillator:
    """Oscilador local copiado do laser do transmissor, com a potência pedida e um desvio de
    frequência opcional [Hz, positivo = azul].
    """
    power: float                      # W
    frequency_offset: float = 0.0
    id: str = "rx.lo"
    output_unit: ClassVar[str] = "sqrt(W)"

    def __call__(self, tx_laser: Signal, ctx: SimContext) -> Signal:
        tx_laser.require(Domain.OPTICAL, self.id)
        if tx_laser.power <= 0.0:
            raise SignalError(f"{self.id}: o laser do transmissor chegou sem potencia.")
        s = tx_laser.samples * np.sqrt(self.power / tx_laser.power)
        if self.frequency_offset != 0.0:
            s = frequency_shift(s, self.frequency_offset, tx_laser.grid.time)
        return tx_laser.with_samples(s)

@dataclass(frozen=True)
class CoherentFrontEnd:
    """[sinal óptico, oscilador local] -> corrente complexa I + i·Q [A], uma linha por
    polarização detectada (`n_pol` = 1 ou 2).
    Com `n_pol` = 1 e um campo (2, N), como o que sai do mux, só a polarização X é detectada, e a
    geometria da saída passa a ter uma polarização.
    """
    photodiode: PhotodiodeConfig
    symbol_rate: float
    id: str                           # chave do sorteio do ruído
    n_pol: int
    output_unit: ClassVar[str] = "A"

    def __call__(self, xs, ctx: SimContext) -> Signal:
        if not isinstance(xs, (list, tuple)) or len(xs) != 2:
            raise SignalError(f"{self.id}: espera duas entradas, o sinal e o oscilador local.")
        signal, lo = xs
        signal.require(Domain.OPTICAL, self.id)
        lo.require(Domain.OPTICAL, self.id)
        c, grid = self.photodiode, signal.grid
        if self.n_pol == 2 and signal.n_pol != 2:
            raise SignalError(f"{self.id}: diversidade de polarizacao pede campo (2, N).")
        h = lowpass_response(grid.freq, c.bandwidth_factor * self.symbol_rate,
                             c.filter_type, c.filter_order)
        lo_field = lo.samples[0] / np.sqrt(self.n_pol)
        out = []
        for p in range(self.n_pol):
            currents = []
            ports = hybrid_photocurrents(signal.samples[p], lo_field, c.responsivity,
                                         c.dark_current)
            for k, i in enumerate(ports):
                role = f"noise{k}" if self.n_pol == 1 else f"noise{'xy'[p]}{k}"
                currents.append(i + receiver_noise(i, grid.sampling_rate,
                                                   ctx.rng_for(self.id, role),
                                                   thermal=c.thermal_noise_density,
                                                   shot=c.shot_noise))
            in_phase = apply_response(currents[0] - currents[1], h, ctx.device)
            quadrature = apply_response(currents[2] - currents[3], h, ctx.device)
            out.append(in_phase + 1j * quadrature)
        return Signal(samples=np.array(out), grid=grid, domain=Domain.ELECTRICAL,
                      geometry=replace(signal.geometry, n_pol=self.n_pol),
                      symbol_rate=self.symbol_rate, channel_id=signal.channel_id)
