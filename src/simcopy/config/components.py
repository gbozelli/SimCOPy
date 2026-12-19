"""Configuração dos componentes: lasers, moduladores, fotodiodo, ADC, filtros e DSP."""

from __future__ import annotations
from dataclasses import dataclass
from typing import Literal
from .errors import ConfigError
from .levels import advanced, development

@dataclass(frozen=True)
class CWLaserConfig:
    """Laser quase-monocromático"""
    power: float = advanced(1e-3)       # W
    linewidth: float = advanced(500e3)  # Hz

@dataclass(frozen=True)
class RateEquationLaserConfig:
    """
    Laser monomodo.
    Só entradas fisicas.
    Tempo de vida de fotons, limiar, R_sp e eficiencia sao derivados em `config/resolve.py`.
    nenhum destes parametros tem valor único na literatura.
    """
    cavity_length: float = advanced()                # m
    cavity_width: float = advanced()                 # m
    cavity_height: float = advanced()                # m
    group_index: float = advanced()                  # n_gr
    mirror_loss: float = advanced()                  # alpha_mir [1/m]
    internal_loss: float = advanced()                # alpha_int [1/m]
    differential_gain: float = advanced()            # sigma_g [m^2]
    transparency_density: float = advanced()         # N_tr [1/m^3]
    confinement: float = advanced()                  # Gamma
    carrier_lifetime: float = advanced()             # tau_c [s]
    spontaneous_emission_factor: float = advanced()  # n_sp
    gain_compression: float = advanced()             # epsilon [m^3]
    linewidth_enhancement: float = advanced()        # alpha_H (beta_c no Agrawal)

@dataclass(frozen=True)
class MZMConfig:
    vpi: float = advanced(5.0)                    # V
    vbias: float = advanced(2.5)                  # V
    insertion_loss_db: float = advanced(6.0)
    extinction_ratio_db: float = advanced(30.0)
    s21_bandwidth: float | None = advanced(None)  # Hz, None = banda infinita
    s21_order: int = advanced(3)                  # Bessel

@dataclass(frozen=True)
class IQMZMConfig:
    """MZM de cada braço do modulador IQ. Sem `vpi` nem `vbias`: cada MZM trabalha sempre no
    nulo, e a excursão é dada por `CoherentTransmitter.drive_depth`, em unidades de V_π."""
    insertion_loss_db: float = advanced(6.0)
    extinction_ratio_db: float = advanced(30.0)
    s21_bandwidth: float | None = advanced(None)  # Hz, None = banda infinita
    s21_order: int = advanced(3)                  # Bessel

@dataclass(frozen=True)
class IQImpairments:
    phase_imbalance_deg: float = advanced(0.0)
    skew: float = advanced(0.0)               # s, atraso de I em relacao a Q
    gain_imbalance_db: float = advanced(0.0)  # ganho do braço Q em relacao ao I

@dataclass(frozen=True)
class PolarizationBeamConfig:
    """Divisor ou combinador de feixe por polarização. O padrão é ideal."""
    angle_deg: float = advanced(0.0)  # eixos do componente em relação a X e Y
    # potência do eixo certo / do outro, em cada porta
    extinction_ratio_db: float = advanced(float("inf"))
    insertion_loss_db: float = advanced(0.0)

    def __post_init__(self):
        if self.extinction_ratio_db <= 0.0:
            raise ConfigError(f"extinction_ratio_db = {self.extinction_ratio_db}: tem de ser "
                              f"positiva (inf = ideal).")
        if self.insertion_loss_db < 0.0:
            raise ConfigError(f"insertion_loss_db = {self.insertion_loss_db}: tem de ser >= 0.")

@dataclass(frozen=True)
class PhotodiodeConfig:
    responsivity: float = advanced(1.0)                  # A/W
    thermal_noise_density: float = advanced(5.76e-12)
    dark_current: float = advanced(0.0)
    shot_noise: bool = development(True)
    bandwidth_factor: float = advanced(1.15)             # banda = fator * symbol_rate
    filter_type: Literal["bessel"] = advanced("bessel")  # fase linear
    filter_order: int = advanced(4)

    def __post_init__(self):
        if self.filter_type != "bessel":
            raise ConfigError(f"photodiode.filter_type = {self.filter_type!r}; o único filtro é "
                              f"'bessel'.")

@dataclass(frozen=True)
class ADCConfig:
    samples_per_symbol: int = development(2)
    resolution_bits: int = advanced(12)
    full_scale_rms: float = advanced(4.0)

@dataclass(frozen=True)
class ElectricalFilterConfig:
    """
    Filtro de Bessel.
    Nenhum valor tem base única na literatura.
    """
    filter_order: int = advanced()
    bandwidth_factor: float = advanced()
    filter_type: Literal["bessel"] = advanced("bessel")

    def __post_init__(self):
        if self.filter_type != "bessel":
            raise ConfigError(f"tx.driver.filter_type = {self.filter_type!r}; o único filtro é "
                              f"'bessel'.")

@dataclass(frozen=True)
class OpticalFilterConfig:
    """Filtro óptico do demultiplexador.
    Sem padrões: o tipo e a banda dependem do cenário."""
    bandwidth: float = advanced()
    filter_type: Literal["rectangular", "supergaussian"] = advanced()
    filter_order: int | None = advanced(None)

    def __post_init__(self):
        if self.filter_type == "supergaussian" and self.filter_order is None:
            raise ConfigError("optical_filter: filter_type = 'supergaussian' exige filter_order.")

@dataclass(frozen=True)
class DSPConfig:
    """
    Processamento digital do receptor coerente.
    mode = "data_aided": a fase, a polarização e o equalizador usam os símbolos conhecidos.
    mode = "blind": o sinal passa pelo ADC (rx.adc) e pelo receptor cego, não conhece os símbolos transmitidos.
    """
    cd_compensation: bool = advanced(True)
    frequency_offset: bool = advanced(False)
    matched_filter: bool = advanced(True)  # tx.pulse = "root_raised_cosine"
    equalizer_taps: int = advanced(7)
    phase_window: int = advanced(21)
    block_length: int = development(64)
    mode: Literal["data_aided", "blind"] = development("data_aided")
    step_size: float = advanced(1e-3)
    cma_iterations: int = advanced(4)
    rde_iterations: int = advanced(0)
    dd_iterations: int = advanced(4)
    test_angles: int = advanced(64)
    stokes_demux: bool = development(True)

    def __post_init__(self):
        if self.mode not in ("data_aided", "blind"):
            raise ConfigError(f"rx.dsp.mode = {self.mode!r}; use 'data_aided' ou 'blind'.")
        if self.equalizer_taps < 1 or self.equalizer_taps % 2 == 0:
            raise ConfigError(f"rx.dsp.equalizer_taps = {self.equalizer_taps}: use um impar.")
        if self.phase_window < 1 or self.block_length < 8:
            raise ConfigError("rx.dsp: phase_window >= 1 e block_length >= 8.")
        if self.step_size <= 0 or self.test_angles < 2:
            raise ConfigError("rx.dsp: step_size > 0 e test_angles >= 2.")
        if min(self.cma_iterations, self.rde_iterations, self.dd_iterations) < 0:
            raise ConfigError("rx.dsp: cma_iterations, rde_iterations e dd_iterations >= 0.")
