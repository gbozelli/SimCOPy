"""DSP do receptor coerente na grade da simulação: dispersão, desvio de frequência e filtro casado."""
from __future__ import annotations
from dataclasses import dataclass
from typing import ClassVar
import numpy as np
from ...core.context import SimContext
from ...core.device import filter_in_frequency
from ...core.signal import Domain, Signal
from ...kernels.rx.dsp import dispersion_compensation_response, estimate_frequency_offset
from ...kernels.tx.pulse_shaping import root_raised_cosine_response

@dataclass(frozen=True)
class DispersionCompensator:
    """Desfaz a dispersão acumulada do enlace, com os valores verdadeiros das fibras."""
    beta2_length: float               # soma de beta2*L das fibras [s^2]
    frequency_shift: float = 0.0      # frequência do oscilador local em relação ao centro [Hz]
    id: str = "rx.cd"
    beta3_length: float = 0.0         # soma de beta3*L das fibras [s^3]
    output_unit: ClassVar[str] = "A"

    def __call__(self, x: Signal, ctx: SimContext) -> Signal:
        x.require(Domain.ELECTRICAL, self.id)
        h = dispersion_compensation_response(x.grid.freq, self.beta2_length, self.frequency_shift,
                                             self.beta3_length)
        return x.with_samples(filter_in_frequency(x.samples, h, ctx.device, axis=1))

@dataclass(frozen=True)
class FrequencyOffsetCompensator:
    """Estima o desvio de frequência pela quarta potência e o desfaz."""
    symbol_rate: float
    id: str = "rx.frequency"
    output_unit: ClassVar[str] = "A"

    def offset(self, x: Signal) -> float:
        """Desvio estimado [Hz], positivo quando o sinal gira no sentido positivo."""
        return estimate_frequency_offset(x.samples, x.grid.sampling_rate, self.symbol_rate / 16.0)

    def __call__(self, x: Signal, ctx: SimContext) -> Signal:
        x.require(Domain.ELECTRICAL, self.id)
        return x.with_samples(x.samples * np.exp(-2j * np.pi * self.offset(x) * x.grid.time))

@dataclass(frozen=True)
class MatchedFilter:
    """Filtro casado ao pulso do transmissor: raiz do cosseno levantado."""
    symbol_rate: float
    rolloff: float
    id: str = "rx.filter"
    output_unit: ClassVar[str] = "A"

    def __call__(self, x: Signal, ctx: SimContext) -> Signal:
        x.require(Domain.ELECTRICAL, self.id)
        h = root_raised_cosine_response(x.grid.freq, self.symbol_rate, self.rolloff)
        return x.with_samples(filter_in_frequency(x.samples, h, ctx.device, axis=1))
