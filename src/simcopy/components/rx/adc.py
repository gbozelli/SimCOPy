"""Conversor analógico-digital e receptor cego, na taxa do DSP."""
from __future__ import annotations
from dataclasses import dataclass, replace
from typing import ClassVar
from ...config.components import ADCConfig
from ...core.context import SimContext
from ...core.signals import DigitalSignal, Domain, SignalError, Waveform
from ...kernels.rx.adc import sample_and_quantize
from ...kernels.rx.dsp import blind_receiver

@dataclass(frozen=True)
class ADC:
    """Corrente complexa na grade da simulação -> sinal digital amostrado e quantizado."""
    adc: ADCConfig
    symbol_rate: float
    sampling_offset: int = 0
    id: str = "rx.adc"
    output_unit: ClassVar[str] = "A"

    def __call__(self, x: Waveform, ctx: SimContext) -> DigitalSignal:
        x.require(Domain.ELECTRICAL, self.id)
        g = x.geometry
        if g.samples_per_symbol % self.adc.samples_per_symbol:
            raise SignalError(f"{self.id}: {g.samples_per_symbol} amostras por simbolo na grade nao "
                              f"sao multiplo das {self.adc.samples_per_symbol} do ADC.")
        decimation = g.samples_per_symbol // self.adc.samples_per_symbol
        samples = sample_and_quantize(x.samples[:g.n_pol], decimation, self.adc.resolution_bits,
                                      self.adc.full_scale_rms, self.sampling_offset % decimation)
        return DigitalSignal(samples=samples, symbol_rate=self.symbol_rate,
                             geometry=replace(g, samples_per_symbol=self.adc.samples_per_symbol),
                             resolution_bits=self.adc.resolution_bits or None,
                             channel_id=x.channel_id)

@dataclass(frozen=True)
class BlindReceiver:
    """Sinal digital a 2 amostras por símbolo -> símbolos, sem os dados transmitidos."""
    modulation: str
    taps: int = 7
    step_size: float = 1e-3
    cma_iterations: int = 4
    rde_iterations: int = 0
    dd_iterations: int = 4
    test_angles: int = 64
    phase_window: int = 21
    stokes_demux: bool = True
    id: str = "rx.dsp"
    output_unit: ClassVar[str] = "adimensional"

    def frequency_offset(self, x: DigitalSignal) -> float:
        """Desvio de frequência estimado [Hz]. Refaz a cadeia inteira: para ter também os
        símbolos, use `symbols_and_offset`."""
        return self._run(x)[1] * x.symbol_rate

    def symbols_and_offset(self, x: DigitalSignal) -> tuple[DigitalSignal, float]:
        """Os símbolos (a saída do bloco) e o desvio de frequência estimado [Hz], numa passada
        só pela cadeia."""
        symbols, offset = self._run(x)
        return self._output(x, symbols), offset * x.symbol_rate

    def _run(self, x: DigitalSignal):
        if x.samples_per_symbol != 2:
            raise SignalError(f"{self.id}: o equalizador fracionario pede 2 amostras por simbolo; "
                              f"chegaram {x.samples_per_symbol} (rx.adc.samples_per_symbol).")
        return blind_receiver(x.samples, self.modulation, taps=self.taps, step=self.step_size,
                              cma_passes=self.cma_iterations, rde_passes=self.rde_iterations,
                              dd_iterations=self.dd_iterations, test_angles=self.test_angles,
                              window=self.phase_window, stokes=self.stokes_demux)

    def __call__(self, x: DigitalSignal, ctx: SimContext) -> DigitalSignal:
        return self._output(x, self._run(x)[0])

    @staticmethod
    def _output(x: DigitalSignal, symbols) -> DigitalSignal:
        return DigitalSignal(samples=symbols, symbol_rate=x.symbol_rate,
                             geometry=replace(x.geometry, samples_per_symbol=1),
                             resolution_bits=x.resolution_bits, channel_id=x.channel_id)
