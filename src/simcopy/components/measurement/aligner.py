"""Casamento da saída do receptor cego com os símbolos transmitidos."""
from __future__ import annotations
from dataclasses import dataclass, replace
from typing import ClassVar
from ...core.context import SimContext
from ...core.signals import DigitalSignal, SignalError
from ...kernels.measurement.coherent import align_to_transmitted

@dataclass(frozen=True)
class TransmittedAligner:
    """[saída do receptor cego, símbolos transmitidos (tx.mapper)] -> símbolos casados com os
    transmitidos: polarização, atraso e giro de múltiplo da simetria da constelação, sem os
    `guard` símbolos de cada borda. O receptor cego não conhece os dados, e quem resolve essas
    ambiguidades é a medida.
    """
    modulation: str
    guard: int
    id: str = "rx.aligner"
    output_unit: ClassVar[str] = "adimensional"

    def __call__(self, xs, ctx: SimContext) -> DigitalSignal:
        if not isinstance(xs, (list, tuple)) or len(xs) != 2:
            raise SignalError(f"{self.id}: espera duas entradas, os simbolos recebidos e os "
                              f"transmitidos.")
        received, sent = xs
        y, _, _ = align_to_transmitted(received.samples, sent.samples, self.modulation)
        n = y.shape[1]
        if n - 2 * self.guard < 2:
            raise SignalError(f"{self.id}: guarda de {self.guard} simbolos por borda nao deixa "
                              f"simbolos ({n} na janela).")
        y = y[:, self.guard:n - self.guard]
        return DigitalSignal(samples=y, symbol_rate=received.symbol_rate,
                             geometry=replace(sent.geometry, n_symbols=y.shape[1]),
                             resolution_bits=received.resolution_bits,
                             channel_id=received.channel_id)
