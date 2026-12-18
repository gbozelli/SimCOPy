"""Configuração dos componentes: lasers, moduladores, fotodiodo, ADC, filtros e DSP."""

from __future__ import annotations
from dataclasses import dataclass
from typing import Literal
from .errors import ConfigError

@dataclass(frozen=True)
class CWLaserConfig:
    """Laser quase-monocromático"""
    power: float = 1e-3           # W
    linewidth: float = 500e3      # Hz

@dataclass(frozen=True)
class RateEquationLaserConfig:
    """
    Laser monomodo.
    Só entradas fisicas.
    Tempo de vida de fotons, limiar, R_sp e eficiencia sao derivados em `config/resolve.py`.
    nenhum destes parametros tem valor único na literatura.
    """
    cavity_length: float              # m
    cavity_width: float               # m
    cavity_height: float              # m
    group_index: float                # n_gr
    mirror_loss: float                # alpha_mir [1/m]
    internal_loss: float              # alpha_int [1/m]
    differential_gain: float          # sigma_g [m^2]
    transparency_density: float       # N_tr [1/m^3]
    confinement: float                # Gamma
    carrier_lifetime: float           # tau_c [s]
    spontaneous_emission_factor: float  # n_sp
    gain_compression: float           # epsilon [m^3]
    linewidth_enhancement: float      # alpha_H (beta_c no Agrawal)

@dataclass(frozen=True)
class MZMConfig:
    vpi: float = 5.0                     # V
    vbias: float = 2.5                   # V
    insertion_loss_db: float = 6.0
    extinction_ratio_db: float = 30.0
    s21_bandwidth: float | None = None   # Hz, None = banda infinita
    s21_order: int = 3                   # Bessel (decisao M5)

@dataclass(frozen=True)
class IQMZMConfig:
    """MZM de cada braço do modulador IQ. Sem `vpi` nem `vbias`: cada MZM trabalha sempre no
    nulo, e a excursão é dada por `CoherentTransmitter.drive_depth`, em unidades de V_π."""
    insertion_loss_db: float = 6.0
    extinction_ratio_db: float = 30.0
    s21_bandwidth: float | None = None   # Hz, None = banda infinita
    s21_order: int = 3                   # Bessel

@dataclass(frozen=True)
class IQImpairments:
    phase_imbalance_deg: float = 0.0
    skew: float = 0.0                    # s, atraso de I em relacao a Q
    gain_imbalance_db: float = 0.0       # ganho do braço Q em relacao ao I

@dataclass(frozen=True)
class PolarizationBeamConfig:
    """Divisor ou combinador de feixe por polarização. O padrão é ideal."""
    angle_deg: float = 0.0                # eixos do componente em relação a X e Y
    extinction_ratio_db: float = float("inf")   # potência do eixo certo / do outro, em cada porta
    insertion_loss_db: float = 0.0

    def __post_init__(self):
        if self.extinction_ratio_db <= 0.0:
            raise ConfigError(f"extinction_ratio_db = {self.extinction_ratio_db}: tem de ser "
                              f"positiva (inf = ideal).")
        if self.insertion_loss_db < 0.0:
            raise ConfigError(f"insertion_loss_db = {self.insertion_loss_db}: tem de ser >= 0.")

@dataclass(frozen=True)
class PhotodiodeConfig:
    responsivity: float = 1.0                    # A/W
    thermal_noise_density: float = 5.76e-12
    dark_current: float = 0.0
    shot_noise: bool = True
    bandwidth_factor: float = 1.15               # banda = fator * symbol_rate
    filter_type: Literal["bessel"] = "bessel"    # fase linear
    filter_order: int = 4

    def __post_init__(self):
        if self.filter_type != "bessel":
            raise ConfigError(f"photodiode.filter_type = {self.filter_type!r}; o único filtro é "
                              f"'bessel'.")

@dataclass(frozen=True)
class ADCConfig:
    samples_per_symbol: int = 2
    resolution_bits: int = 12
    full_scale_rms: float = 4.0

@dataclass(frozen=True)
class ElectricalFilterConfig:
    """
    Filtro de Bessel.
    Nenhum valor tem base única na literatura.
    """
    filter_order: int
    bandwidth_factor: float
    filter_type: Literal["bessel"] = "bessel"

    def __post_init__(self):
        if self.filter_type != "bessel":
            raise ConfigError(f"tx.driver.filter_type = {self.filter_type!r}; o único filtro é "
                              f"'bessel'.")

@dataclass(frozen=True)
class OpticalFilterConfig:
    """Filtro óptico do demultiplexador.
    Sem padrões: tipo e banda estao na duvida 30."""
    bandwidth: float
    filter_type: Literal["rectangular", "supergaussian"]
    filter_order: int | None = None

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
    cd_compensation: bool = True
    frequency_offset: bool = False
    matched_filter: bool = True         # tx.pulse = "root_raised_cosine"
    equalizer_taps: int = 7
    phase_window: int = 21
    block_length: int = 64
    mode: Literal["data_aided", "blind"] = "data_aided"
    step_size: float = 1e-3
    cma_iterations: int = 4
    rde_iterations: int = 0
    dd_iterations: int = 4
    test_angles: int = 64
    stokes_demux: bool = True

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
