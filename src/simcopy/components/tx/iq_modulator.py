"""Modulador em quadratura do transmissor coerente."""
from __future__ import annotations
from dataclasses import dataclass, replace
from typing import ClassVar
import numpy as np
from ...config.components import IQImpairments, IQMZMConfig
from ...core.context import SimContext
from ...core.signal import Domain, Signal, SignalError
from ...kernels.common.filters import apply_response, lowpass_response
from ...kernels.tx.modulator import arcsin_predistortion, iq_field
from .modulator import arm_amplitudes

@dataclass(frozen=True)
class IQModulator:
    """[portadora óptica, sinal elétrico I + i·Q] -> campo óptico (2, N). Com duas linhas no
    sinal elétrico, a portadora é dividida entre dois moduladores IQ, X e Y.

    As tensões são normalizadas por V_π: cada MZM fica no nulo, e `drive_depth` é a excursão.
    """
    mzm: IQMZMConfig
    iq: IQImpairments
    drive_depth: float
    predistortion: bool
    id: str = "tx.modulator"
    output_unit: ClassVar[str] = "sqrt(W)"

    def arm_voltage(self, s: np.ndarray) -> np.ndarray:
        """Tensão por braço, em unidades de V_π, para o sinal real s de uma quadratura."""
        if self.predistortion:
            limit = 1.0 / self.drive_depth
            return arcsin_predistortion(np.clip(s, -limit, limit), 1.0, self.drive_depth)
        return 0.5 * self.drive_depth * s

    def __call__(self, xs, ctx: SimContext) -> Signal:
        if not isinstance(xs, (list, tuple)) or len(xs) != 2:
            raise SignalError(f"{self.id}: espera duas entradas, a portadora e o sinal eletrico.")
        carrier, drive = xs
        carrier.require(Domain.OPTICAL, self.id)
        drive.require(Domain.ELECTRICAL, self.id)
        fields = [self._modulate(carrier.samples[0] / np.sqrt(drive.n_pol), s, drive.grid,
                                 ctx.device) for s in drive.samples]
        if drive.n_pol == 1:
            fields.append(np.zeros_like(fields[0]))
        return replace(carrier, samples=np.array(fields), symbol_rate=drive.symbol_rate)

    def _modulate(self, carrier: np.ndarray, s: np.ndarray, grid,
                  device: str = "cpu") -> np.ndarray:
        """Um modulador IQ: portadora (N,) e sinal elétrico (N,) -> campo (N,)."""
        m = self.mzm
        v_i, v_q = self.arm_voltage(s.real), self.arm_voltage(s.imag)
        if self.iq.skew != 0.0:
            v_i = apply_response(v_i, np.exp(-1j * grid.omega * self.iq.skew), device)
        if m.s21_bandwidth is not None:
            h = lowpass_response(grid.freq, m.s21_bandwidth, "bessel", m.s21_order)
            v_i, v_q = apply_response(v_i, h, device), apply_response(v_q, h, device)
        a1, a2 = arm_amplitudes(m.insertion_loss_db, m.extinction_ratio_db)
        theta = 0.5 * np.pi + np.deg2rad(self.iq.phase_imbalance_deg)
        q_gain = 10.0 ** (self.iq.gain_imbalance_db / 20.0)
        return iq_field(carrier, v_i, v_q, 1.0, 1.0, theta, a1, a2, q_gain)
