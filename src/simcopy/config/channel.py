"""Configuração dos canais: formatos, polarização, transmissores e receptores."""

from __future__ import annotations
from dataclasses import dataclass
from enum import Enum
from typing import Literal, Union
from .components import (ADCConfig, CWLaserConfig, DSPConfig, ElectricalFilterConfig,
                         IQImpairments, IQMZMConfig, MZMConfig, OpticalFilterConfig,
                         PhotodiodeConfig, PolarizationBeamConfig, RateEquationLaserConfig)
from .errors import ConfigError
from .levels import advanced, basic, development

class Pol(Enum):
    SP = 1
    DP = 2
    @property
    def n_pol(self) -> int: return self.value

@dataclass(frozen=True)
class Modulation:
    name: str
    bits_per_symbol: int
    gray: bool = True

OOK   = Modulation("OOK", 1)
PAM4  = Modulation("PAM4", 2)
BPSK  = Modulation("BPSK", 1)
QPSK  = Modulation("QPSK", 2)
QAM16 = Modulation("16QAM", 4)
QAM64 = Modulation("64QAM", 6)
IMDD_FORMATS = {"OOK": OOK, "PAM4": PAM4}
# Os formatos coerentes são os que têm mapeamento em kernels/common/mapping.py (o 32QAM, em cruz, ainda não).
DCS_FORMATS = {"BPSK": BPSK, "QPSK": QPSK, "16QAM": QAM16, "64QAM": QAM64}
SQUARE_QAM_FORMATS = ("16QAM", "64QAM")    # os que pedem o filtro casado com a raiz do cosseno

@dataclass(frozen=True)
class DirectModulation:
    """Laser de modulação direta."""
    laser: RateEquationLaserConfig = advanced()
    bias_ratio: float = advanced()        # I_b/I_th
    modulation_ratio: float = advanced()  # I_m/I_th
    scheme: Literal["direct"] = basic("direct")

@dataclass(frozen=True)
class ExternalModulation:
    """Laser CW + MZM em push-pull na quadratura"""
    scheme: Literal["external"] = basic("external")
    laser: CWLaserConfig = advanced(factory=CWLaserConfig)
    mzm: MZMConfig = advanced(factory=MZMConfig)
    drive_amplitude: float = advanced(0.25)  # pico por braço / V_pi

@dataclass(frozen=True)
class IMDDTransmitter:
    # Padrão: modulação externa (CW), que tem valores padrão.
    # A mod. direta exige os parâmetros de RE, sem valor padrão.
    frontend: Union[DirectModulation, ExternalModulation] = basic(factory=ExternalModulation)
    # None = NRZ sem filtro (fins de teste)
    driver: ElectricalFilterConfig | None = advanced(None)
    rolloff: float = advanced(0.2)

@dataclass(frozen=True)
class IMDDReceiver:
    photodiode: PhotodiodeConfig = advanced(factory=PhotodiodeConfig)
    adc: ADCConfig = advanced(factory=ADCConfig)
    # demux, obrigatório com mais de um canal
    optical_filter: OpticalFilterConfig | None = advanced(None)

@dataclass(frozen=True)
class CoherentTransmitter:
    laser: CWLaserConfig = advanced(factory=CWLaserConfig)
    mzm: IQMZMConfig = advanced(factory=IQMZMConfig)
    iq: IQImpairments = advanced(factory=IQImpairments)
    rolloff: float = advanced(0.18)
    drive_depth: float = advanced(1.0)
    predistortion: bool = development(True)
    # Pulso do transmissor: cosseno levantado inteiro ou a raiz dele.
    # Pede o filtro casado no receptor.
    pulse: Literal["raised_cosine", "root_raised_cosine"] = advanced("raised_cosine")
    # combinador das duas polarizacoes, so na dupla
    pbc: PolarizationBeamConfig = advanced(factory=PolarizationBeamConfig)

    def __post_init__(self):
        if not 0.0 < self.drive_depth <= 1.0:
            raise ConfigError(f"tx.drive_depth = {self.drive_depth}: a excursao do campo vai de 0 "
                              f"(exclusivo) a 1 (o MZM inteiro, de -1 a 1).")
        if self.pulse not in ("raised_cosine", "root_raised_cosine"):
            raise ConfigError(f"tx.pulse = {self.pulse!r}; use 'raised_cosine' ou "
                              f"'root_raised_cosine'.")

@dataclass(frozen=True)
class CoherentReceiver:
    lo: CWLaserConfig = advanced(factory=CWLaserConfig)
    lo_frequency_offset: float = advanced(500e6)
    photodiode: PhotodiodeConfig = advanced(factory=PhotodiodeConfig)
    adc: ADCConfig = advanced(factory=ADCConfig)
    optical_bandwidth: float = advanced(70e9)
    # free: laser próprio
    # tx_laser: cópia do laser do transmissor
    lo_source: Literal["free", "tx_laser"] = advanced("free")
    optical_filter_order: int = advanced(3)
    # divisor das duas polarizacoes, so na dupla
    pbs: PolarizationBeamConfig = advanced(factory=PolarizationBeamConfig)
    # None = sem DSP (uma polarização, sem fibra/com fibra compensadora)
    dsp: DSPConfig | None = advanced(None)

    def __post_init__(self):
        if self.lo_source not in ("free", "tx_laser"):
            raise ConfigError(f"rx.lo_source = {self.lo_source!r}; use 'free' ou 'tx_laser'.")
        if self.dsp is not None and self.dsp.mode == "blind" and self.adc.samples_per_symbol != 2:
            raise ConfigError(f"rx.dsp.mode = 'blind' pede rx.adc.samples_per_symbol = 2 (chegou "
                              f"{self.adc.samples_per_symbol}): o equalizador cego trabalha a T/2.")

@dataclass(frozen=True)
class IMDDChannel:
    index: int = basic()
    symbol_rate: float = basic()
    seed: int = advanced()
    modulation: Modulation = basic(OOK)
    launch_power: float | None = basic(None)
    tx: IMDDTransmitter = basic(factory=IMDDTransmitter)
    rx: IMDDReceiver = basic(factory=IMDDReceiver)
    kind: Literal["imdd"] = basic("imdd")
    @property
    def pol(self) -> Pol: return Pol.SP

    def __post_init__(self):
        if self.modulation.name not in IMDD_FORMATS:
            raise ConfigError(
                f"Canal {self.index}: modulacao '{self.modulation.name}' nao se aplica.\n"
                f"  Causa: channel.kind = IMDD.\n"
                f"  Formatos disponiveis: {sorted(IMDD_FORMATS)}.\n"
                f"  Se voce quer {self.modulation.name}, mude kind para 'dcs'.")

@dataclass(frozen=True)
class CoherentChannel:
    index: int = basic()
    symbol_rate: float = basic()
    seed: int = advanced()
    modulation: Modulation = basic(QAM16)
    pol: Pol = basic(Pol.DP)
    launch_power: float | None = basic(None)
    tx: CoherentTransmitter = basic(factory=CoherentTransmitter)
    rx: CoherentReceiver = basic(factory=CoherentReceiver)
    kind: Literal["dcs"] = basic("dcs")

    def __post_init__(self):
        if self.modulation.name not in DCS_FORMATS:
            raise ConfigError(
                f"Canal {self.index}: modulacao '{self.modulation.name}' nao se aplica.\n"
                f"  Causa: channel.kind = DCS.\n"
                f"  Formatos disponiveis: {sorted(DCS_FORMATS)}.\n"
                f"  Se voce quer {self.modulation.name}, mude kind para 'imdd'.")
        if self.rx.dsp is None:
            if self.pol is not Pol.SP:
                raise ConfigError(f"Canal {self.index}: pol = {self.pol.name} pede rx.dsp (quem "
                                  f"separa as polarizações é o DSP). Use `dsp: {{}}` para os "
                                  f"padrões.")
            if self.modulation.name in SQUARE_QAM_FORMATS and self.tx.pulse == "root_raised_cosine":
                raise ConfigError(f"Canal {self.index}: tx.pulse = 'root_raised_cosine' com "
                                  f"{self.modulation.name} pede o filtro casado de rx.dsp.")

ChannelConfig = Union[IMDDChannel, CoherentChannel]
