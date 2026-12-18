"""Receptor coerente com os símbolos transmitidos conhecidos."""
from __future__ import annotations
from dataclasses import dataclass, replace
from typing import ClassVar
from ...config.components import DSPConfig
from ...core.context import SimContext
from ...core.signals import DigitalSignal, Domain, SignalError
from ...kernels.measurement.data_aided import data_aided_receiver

@dataclass(frozen=True)
class DataAidedReceiver:
    """[sinal I + i·Q (n_pol, N), símbolos transmitidos (saída do tx.mapper)] -> símbolos
    equalizados, uma amostra por símbolo, já alinhados aos transmitidos. Os `guard` símbolos de
    cada borda ficam fora. Usa os símbolos transmitidos como referência (instante, frequência,
    fase, polarização e equalizador), para que a medida veja a física do enlace sem a convergência
    de um algoritmo cego. Por isso importa de 'kernels/measurement', com uma exceção no
    import-linter.
    """
    samples_per_symbol: int
    guard: int
    dsp: DSPConfig
    id: str = "rx.dsp"
    output_unit: ClassVar[str] = "adimensional"

    def __call__(self, xs, ctx: SimContext) -> DigitalSignal:
        if not isinstance(xs, (list, tuple)) or len(xs) != 2:
            raise SignalError(f"{self.id}: espera duas entradas, o sinal e os simbolos "
                              f"transmitidos.")
        signal, sent = xs
        signal.require(Domain.ELECTRICAL, self.id)
        if not isinstance(sent, DigitalSignal) or sent.samples_per_symbol != 1:
            raise SignalError(f"{self.id}: a segunda entrada sao os simbolos transmitidos, um por "
                              f"amostra (tx.mapper).")
        d = self.dsp
        y, _ = data_aided_receiver(signal.samples[:sent.n_pol], sent.samples,
                                   self.samples_per_symbol, self.guard, taps=d.equalizer_taps,
                                   phase_window=d.phase_window, block_length=d.block_length)
        return DigitalSignal(samples=y, symbol_rate=sent.symbol_rate,
                             geometry=replace(sent.geometry, n_symbols=y.shape[1]),
                             channel_id=signal.channel_id)
