"""Amplificador EDFA."""

from __future__ import annotations
from dataclasses import dataclass
from typing import ClassVar
import numpy as np
from scipy.optimize import brentq
from ...config.system import AmplifierConfig, ConfigError
from ...core.context import SimContext
from ...core.signals import Domain, SignalError, Waveform
from ...core.units import db_to_lin
from ...kernels.amplifier import amplify, ase_psd, nsp_from_noise_figure

@dataclass(frozen=True)
class Amplifier:
    amplifier: AmplifierConfig
    frequency: float                  # frequencia central da banda [Hz]
    n_channels: int = 1               # pot. total = n_channels x pot. por canal (output_power)
    id: str = "amplifier"
    # banda ocupada pelos canais [Hz], relativa ao centro da grade (menor, maior), None = grade toda
    signal_band: tuple[float, float] | None = None
    output_unit: ClassVar[str] = "sqrt(W)"

    def __post_init__(self):
        a = self.amplifier
        if a.mode == "fixed_gain" and a.gain_db is None:
            raise ConfigError(f"{self.id}: mode = 'fixed_gain' exige gain_db.")
        if a.mode == "target_output_power" and a.output_power is None:
            raise ConfigError(f"{self.id}: mode = 'target_output_power' exige output_power "
                              f"(W por canal) ou output_power_dbm.")
        if a.saturation_power is not None:
            if a.saturation_power <= 0:
                raise ConfigError(f"{self.id}: saturation_power deve ser positiva.")
            if a.mode != "fixed_gain":
                raise ConfigError(f"{self.id}: saturation_power so vale no modo 'fixed_gain', em "
                                  f"que gain_db e o ganho de pequeno sinal. No controlado por "
                                  f"potencia o ganho e o que o controle impoe.")

    def input_power(self, x: Waveform) -> float:
        """
        Potência de entrada que o controle por potencia vê [W]
        Pode ser a banda ocupada pelos canais, ou a total se `signal_band` for None.
        """
        if self.signal_band is None:
            return x.power
        low, high = self.signal_band
        f = x.grid.optical_frequency
        inside = (f >= low) & (f <= high)
        spectrum = np.abs(np.fft.fft(x.samples, axis=1)) ** 2
        return float(np.sum(spectrum[:, inside]) / x.grid.n_samples ** 2)

    def gain(self, x: Waveform) -> float:
        """Ganho de potência linear para a entrada x (saturado, se houver saturation_power)."""
        a = self.amplifier
        if a.mode != "fixed_gain":
            return self.n_channels * a.output_power / self.input_power(x)
        g0 = db_to_lin(a.gain_db)
        if a.saturation_power is None or g0 <= 1.0:
            return g0
        # Só a banda dos canais, como no modo controlado: a ASE fora dela depende da taxa de
        # amostragem, e com ela o ganho saturado mudaria com a grade.
        ratio = self.input_power(x) / a.saturation_power
        return brentq(lambda g: np.log(g) + (g - 1.0) * ratio - np.log(g0), 1.0, g0,
                      xtol=1e-12, rtol=1e-12)

    def __call__(self, x: Waveform, ctx: SimContext) -> Waveform:
        x.require(Domain.OPTICAL, self.id)
        g = self.gain(x)
        if g < 1.0 and self.amplifier.mode == "fixed_gain":
            raise SignalError(f"{self.id}: gain_db = {self.amplifier.gain_db} dB da ganho {g:.3f} "
                              f"< 1; um ganho negativo em dB nao e um amplificador.")
        if g < 1.0:
            raise SignalError(f"{self.id}: o alvo de {self.n_channels * self.amplifier.output_power:.3e} W "
                              f"exigiria ganho {g:.3f} < 1 (entrada de {self.input_power(x):.3e} W).")
        f_n = db_to_lin(self.amplifier.noise_figure_db)
        psd = ase_psd(nsp_from_noise_figure(f_n, g), g, self.frequency) if g > 1.0 else 0.0
        out = amplify(x.samples, g, psd, x.grid.sampling_rate, ctx.rng_for(self.id, "ase"))
        return x.with_samples(out)
