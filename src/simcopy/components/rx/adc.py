"""Conversor analógico-digital e receptor cego, na taxa do DSP."""
from __future__ import annotations
from dataclasses import dataclass, replace
from typing import ClassVar
import numpy as np
from ...config.components import ADCConfig, DSPConfig
from ...core.context import SimContext
from ...core.signal import Domain, Signal, SignalError
from ...kernels.rx.adc import resample, sample_and_quantize
from ...kernels.rx.dsp import blind_receiver

@dataclass(frozen=True)
class ADC:
    """Corrente complexa na grade da simulação -> sinal digital amostrado e quantizado."""
    adc: ADCConfig
    symbol_rate: float
    sampling_offset: int = 0
    id: str = "rx.adc"
    output_unit: ClassVar[str] = "A"

    def __call__(self, x: Signal, ctx: SimContext) -> Signal:
        x.require(Domain.ELECTRICAL, self.id)
        g, a = x.geometry, self.adc
        ratio = x.grid.sampling_rate / (a.samples_per_symbol * self.symbol_rate)
        decimation = round(ratio)
        if decimation >= 1 and abs(ratio - decimation) <= 1e-9 * ratio:
            samples = sample_and_quantize(x.samples[:g.n_pol], decimation, a.resolution_bits,
                                          a.full_scale_rms, self.sampling_offset % decimation)
        else:
            # razão fracionária: reamostra pela FFT, com o deslocamento em amostras da grade
            shifted = np.roll(x.samples[:g.n_pol], -self.sampling_offset, axis=1)
            samples = sample_and_quantize(resample(shifted, round(x.grid.n_samples / ratio),
                                                   ctx.device),
                                          1, a.resolution_bits, a.full_scale_rms)
        return Signal.at_rate(samples=samples, symbol_rate=self.symbol_rate,
                              geometry=replace(g, samples_per_symbol=self.adc.samples_per_symbol),
                              resolution_bits=self.adc.resolution_bits or None,
                              channel_id=x.channel_id)

@dataclass(frozen=True)
class BlindReceiver:
    """Sinal digital a 2 amostras por símbolo -> símbolos, sem os dados transmitidos. Os
    parâmetros do equalizador e da busca de fase vêm de `dsp`."""
    modulation: str
    dsp: DSPConfig
    id: str = "rx.dsp"
    output_unit: ClassVar[str] = "adimensional"

    def frequency_offset(self, x: Signal) -> float:
        """Desvio de frequência estimado [Hz]. Refaz a cadeia inteira: para ter também os
        símbolos, use `symbols_and_offset`."""
        return self._run(x)[1] * x.symbol_rate

    def symbols_and_offset(self, x: Signal) -> tuple[Signal, float]:
        """Os símbolos (a saída do bloco) e o desvio de frequência estimado [Hz], numa passada
        só pela cadeia."""
        symbols, offset = self._run(x)
        return self._output(x, symbols), offset * x.symbol_rate

    def _run(self, x: Signal):
        if x.samples_per_symbol != 2:
            raise SignalError(f"{self.id}: o equalizador fracionario pede 2 amostras por simbolo; "
                              f"chegaram {x.samples_per_symbol} (rx.adc.samples_per_symbol).")
        d = self.dsp
        return blind_receiver(x.samples, self.modulation, taps=d.equalizer_taps, step=d.step_size,
                              cma_passes=d.cma_iterations, rde_passes=d.rde_iterations,
                              dd_iterations=d.dd_iterations, test_angles=d.test_angles,
                              window=d.phase_window, stokes=d.stokes_demux)

    def __call__(self, x: Signal, ctx: SimContext) -> Signal:
        return self._output(x, self._run(x)[0])

    @staticmethod
    def _output(x: Signal, symbols) -> Signal:
        return Signal.at_rate(samples=symbols, symbol_rate=x.symbol_rate,
                              geometry=replace(x.geometry, samples_per_symbol=1),
                              resolution_bits=x.resolution_bits, channel_id=x.channel_id)
