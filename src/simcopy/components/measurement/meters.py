"""Medidores: o último estágio de cada canal. Recebem o sinal do receptor e os bits transmitidos
e devolvem o registro da medida. Nada aqui sorteia: o resultado só depende das entradas."""
from __future__ import annotations
from dataclasses import dataclass
from typing import ClassVar
from ...core.context import SimContext
from ...core.signals import DigitalSignal, SignalError
from ...kernels.common.mapping import BITS_PER_SYMBOL
from ...kernels.measurement.coherent import (CoherentMeasurement, measure_blind, measure_coherent,
                                             measure_data_aided, normalized_symbols)
from ...kernels.measurement.information import InformationMeasurement, measure_information
from ...kernels.measurement.imdd import PAMMeasurement, QMeasurement, measure_ook, measure_pam

def _inputs(xs, n: int, who: str, what: str):
    if not isinstance(xs, (list, tuple)) or len(xs) != n:
        raise SignalError(f"{who}: espera {n} entradas, {what}.")
    return xs

@dataclass(frozen=True)
class OOKMeter:
    """[corrente (Waveform), bits] -> QMeasurement: limiar ótimo, fator Q e erros contados."""
    samples_per_symbol: int
    guard: int
    id: str = "measure"
    output_unit: ClassVar[str | None] = None

    def __call__(self, xs, ctx: SimContext) -> QMeasurement:
        current, bits = _inputs(xs, 2, self.id, "a corrente e os bits transmitidos")
        return measure_ook(current.samples[0].real, bits.data[0], self.samples_per_symbol,
                           guard=self.guard)

@dataclass(frozen=True)
class PAMMeter:
    """[corrente (Waveform), bits] -> PAMMeasurement: um limiar e um Q por olho."""
    bits_per_symbol: int
    samples_per_symbol: int
    guard: int
    id: str = "measure"
    output_unit: ClassVar[str | None] = None

    def __call__(self, xs, ctx: SimContext) -> PAMMeasurement:
        current, bits = _inputs(xs, 2, self.id, "a corrente e os bits transmitidos")
        return measure_pam(current.samples[0].real, bits.data[0], self.bits_per_symbol,
                           self.samples_per_symbol, guard=self.guard)

@dataclass(frozen=True)
class CoherentMeter:
    """[corrente I + i·Q (Waveform), bits] -> CoherentMeasurement, sem DSP: o instante dos
    símbolos e o ganho complexo saem daqui."""
    modulation: str
    samples_per_symbol: int
    guard: int
    id: str = "measure"
    output_unit: ClassVar[str | None] = None

    def __call__(self, xs, ctx: SimContext) -> CoherentMeasurement:
        current, bits = _inputs(xs, 2, self.id, "a corrente e os bits transmitidos")
        return measure_coherent(current.samples[0], bits.data[0], self.modulation,
                                self.samples_per_symbol, guard=self.guard)

@dataclass(frozen=True)
class SymbolMeter:
    """[símbolos do DataAidedReceiver, bits, sinal na entrada do DSP] -> CoherentMeasurement. Os
    símbolos já chegam alinhados; o instante de decisão é refeito no sinal da entrada do DSP."""
    modulation: str
    samples_per_symbol: int
    guard: int
    id: str = "measure"
    output_unit: ClassVar[str | None] = None

    def __call__(self, xs, ctx: SimContext) -> CoherentMeasurement:
        symbols, bits, signal = _inputs(
            xs, 3, self.id, "os simbolos equalizados, os bits transmitidos e o sinal do DSP")
        return measure_data_aided(symbols.samples, signal.samples[:symbols.n_pol], bits.data,
                                  self.modulation, self.samples_per_symbol, self.guard)

@dataclass(frozen=True)
class BlindMeter:
    """[saída do receptor cego, bits] -> CoherentMeasurement. Refaz o casamento com os dados
    (polarização, atraso e giro), de onde saem o atraso e os saltos de fase."""
    modulation: str
    guard: int
    id: str = "measure"
    output_unit: ClassVar[str | None] = None

    def __call__(self, xs, ctx: SimContext) -> CoherentMeasurement:
        symbols, bits = _inputs(xs, 2, self.id, "os simbolos do receptor cego e os bits")
        return measure_blind(symbols.samples, bits.data, self.modulation, self.guard)[0]

@dataclass(frozen=True)
class InformationMeter:
    """[símbolos ou corrente, bits] -> InformationMeasurement (MI e GMI). Os símbolos (saída do
    rx.dsp com os símbolos conhecidos, ou do rx.aligner no modo cego) já chegam alinhados e sem os
    `guard` símbolos de cada borda. Sem DSP, a corrente I + i·Q é amostrada e normalizada como no
    CoherentMeter. Só existe com a chave `mutual_information` da simulação."""
    modulation: str
    samples_per_symbol: int
    guard: int
    id: str = "information"
    output_unit: ClassVar[str | None] = None

    def __call__(self, xs, ctx: SimContext) -> InformationMeasurement:
        received, bits = _inputs(xs, 2, self.id,
                                 "os simbolos (ou a corrente) e os bits transmitidos")
        if not isinstance(received, DigitalSignal):
            y, b, *_ = normalized_symbols(received.samples[0], bits.data[0], self.modulation,
                                          self.samples_per_symbol, self.guard)
            return measure_information(y, b, self.modulation)
        k = BITS_PER_SYMBOL[self.modulation]
        first, last = self.guard, bits.data.shape[1] // k - self.guard
        if received.samples.shape[1] != last - first:
            raise SignalError(f"{self.id}: espera os simbolos alinhados sem as guardas "
                              f"({last - first} por polarizacao), recebeu "
                              f"{received.samples.shape[1]}.")
        return measure_information(received.samples, bits.data[:received.n_pol, first * k:last * k],
                                   self.modulation)
