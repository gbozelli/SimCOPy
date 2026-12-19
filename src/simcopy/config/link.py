"""Configuração do enlace: fibra, birrefringência, amplificadores, vãos e mux."""

from __future__ import annotations
from dataclasses import dataclass
from typing import Literal
from ..core.units import pmd_ps_sqrt_km_to_si
from .components import OpticalFilterConfig
from .errors import ConfigError
from .levels import advanced, basic, development

@dataclass(frozen=True)
class BirefringenceConfig:
    # s/√m (0,1 ps/√km), pelo DGD rms: depois de L, o DGD rms é D·√L. Folhas de dados
    # dão o coeficiente pelo DGD médio, que passa para o rms com core.units.pmd_mean_to_rms.
    pmd_coefficient: float = advanced(pmd_ps_sqrt_km_to_si(0.1))
    correlation_length: float = development(50.0)  # m
    enabled: bool = advanced(True)

@dataclass(frozen=True)
class FiberConfig:
    length: float = basic()
    attenuation: float = advanced(0.2e-3)     # dB/m
    dispersion: float = advanced(16e-6)       # s/m^2
    n2: float = advanced(2.6e-20)             # m^2/W
    effective_area: float = advanced(80e-12)  # m^2
    birefringence: BirefringenceConfig = advanced(factory=BirefringenceConfig)
    dispersion_slope: float | None = advanced(None)

@dataclass(frozen=True)
class AmplifierConfig:
    mode: Literal["fixed_gain", "target_output_power"] = basic("target_output_power")
    gain_db: float | None = basic(None)
    # W/canal, total = N_canais x output_power
    output_power: float | None = basic(None)
    noise_figure_db: float = basic(5.0)
    saturation_power: float | None = advanced(None)  # W

    def __post_init__(self):
        if self.mode == "fixed_gain" and self.gain_db is None:
            raise ConfigError("mode = 'fixed_gain' exige gain_db.")
        if self.mode == "target_output_power" and self.output_power is None:
            raise ConfigError("mode = 'target_output_power' exige output_power (W por canal) ou "
                              "output_power_dbm.")
        if self.saturation_power is not None:
            if self.saturation_power <= 0:
                raise ConfigError("saturation_power deve ser positiva.")
            if self.mode != "fixed_gain":
                raise ConfigError("saturation_power só vale no modo 'fixed_gain', em que gain_db é "
                                  "o ganho de pequeno sinal. No controlado por potência, o ganho é "
                                  "o que o controle impõe.")

@dataclass(frozen=True)
class SpanConfig:
    fiber: FiberConfig = basic()
    amplifier: AmplifierConfig | None = basic(None)

@dataclass(frozen=True)
class LinkConfig:
    spans: tuple[SpanConfig, ...] = basic()
    booster: AmplifierConfig | None = basic(None)  # antes da fibra
    @property
    def n_spans(self): return len(self.spans)

@dataclass(frozen=True)
class MuxConfig:
    """
    Multiplexador WDM. 
    optical_filter = None: soma sem filtro.
    optical_filter != None: cada entrada passa por um filtro centrado no seu canal antes da soma.
    """
    insertion_loss_db: float = advanced(0.0)
    optical_filter: OpticalFilterConfig | None = advanced(None)
