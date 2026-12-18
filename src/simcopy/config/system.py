"""Configuração do sistema"""

from __future__ import annotations
from dataclasses import dataclass, field
from enum import Enum
from typing import Literal, Union

from simcopy.core.units import frequency_to_wavelength

class ConfigError(ValueError): pass
 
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
# Os formatos coerentes são os que têm mapeamento em kernels/mapping.py (o 32QAM, em cruz, ainda não).
DCS_FORMATS = {"BPSK": BPSK, "QPSK": QPSK, "16QAM": QAM16, "64QAM": QAM64}
SQUARE_QAM_FORMATS = ("16QAM", "64QAM")    # os que pedem o filtro casado com a raiz do cosseno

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
class PhotodiodeConfig:
    responsivity: float = 1.0                    # A/W
    thermal_noise_density: float = 5.76e-12
    dark_current: float = 0.0
    shot_noise: bool = True
    bandwidth_factor: float = 1.15               # banda = fator * symbol_rate
    filter_type: Literal["bessel", "butterworth"] = "bessel"   # fase linear
    filter_order: int = 4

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
    filter_type: Literal["bessel", "butterworth"] = "bessel" # tirar butterworth

@dataclass(frozen=True)
class DirectModulation:
    """Laser de modulação direta."""
    laser: RateEquationLaserConfig
    bias_ratio: float                    # I_b/I_th
    modulation_ratio: float              # I_m/I_th
    scheme: Literal["direct"] = "direct"

@dataclass(frozen=True)
class ExternalModulation:
    """Laser CW + MZM em push-pull na quadratura"""
    scheme: Literal["external"] = "external"
    laser: CWLaserConfig = field(default_factory=CWLaserConfig)
    mzm: MZMConfig = field(default_factory=MZMConfig)
    drive_amplitude: float = 0.25        # pico por braço / V_pi

@dataclass(frozen=True)
class IMDDTransmitter:
    # Padrão: modulação externa (CW), que tem valores padrão.
    # A mod. direta exige os parâmetros de RE, sem valor padrão.
    frontend: Union[DirectModulation, ExternalModulation] = field(
        default_factory=ExternalModulation)
    driver: ElectricalFilterConfig | None = None   # None = NRZ sem filtro (fins de teste)
    rolloff: float = 0.2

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
class IMDDReceiver:
    photodiode: PhotodiodeConfig = field(default_factory=PhotodiodeConfig)
    adc: ADCConfig = field(default_factory=ADCConfig)
    optical_filter: OpticalFilterConfig | None = None   # demux, obrigatório com mais de um canal

@dataclass(frozen=True)
class CoherentTransmitter:
    laser: CWLaserConfig = field(default_factory=CWLaserConfig)
    mzm: IQMZMConfig = field(default_factory=IQMZMConfig)
    iq: IQImpairments = field(default_factory=IQImpairments)
    rolloff: float = 0.18
    drive_depth: float = 1.0
    predistortion: bool = True
    # Pulso do transmissor: cosseno levantado inteiro ou a raiz dele.
    # Pede o filtro casado no receptor.
    pulse: Literal["raised_cosine", "root_raised_cosine"] = "raised_cosine"

    def __post_init__(self):
        if not 0.0 < self.drive_depth <= 1.0:
            raise ConfigError(f"tx.drive_depth = {self.drive_depth}: a excursao do campo vai de 0 "
                              f"(exclusivo) a 1 (o MZM inteiro, de -1 a 1).")
        if self.pulse not in ("raised_cosine", "root_raised_cosine"):
            raise ConfigError(f"tx.pulse = {self.pulse!r}; use 'raised_cosine' ou "
                              f"'root_raised_cosine'.")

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

@dataclass(frozen=True)
class CoherentReceiver:
    lo: CWLaserConfig = field(default_factory=CWLaserConfig)
    lo_frequency_offset: float = 500e6
    photodiode: PhotodiodeConfig = field(default_factory=PhotodiodeConfig)
    adc: ADCConfig = field(default_factory=ADCConfig)
    optical_bandwidth: float = 70e9
    # free: laser próprio
    # tx_laser: cópia do laser do transmissor
    lo_source: Literal["free", "tx_laser"] = "free"
    optical_filter_order: int = 3
    dsp: DSPConfig | None = None         # None = sem DSP (uma polarização, sem fibra/com fibra compensadora)

    def __post_init__(self):
        if self.lo_source not in ("free", "tx_laser"):
            raise ConfigError(f"rx.lo_source = {self.lo_source!r}; use 'free' ou 'tx_laser'.")
        if self.dsp is not None and self.dsp.mode == "blind" and self.adc.samples_per_symbol != 2:
            raise ConfigError(f"rx.dsp.mode = 'blind' pede rx.adc.samples_per_symbol = 2 (chegou "
                              f"{self.adc.samples_per_symbol}): o equalizador cego trabalha a T/2.")

@dataclass(frozen=True)
class BirefringenceConfig:
    # s/sqrt(m) = 0,1 ps/sqrt(km), pelo DGD rms: depois de L, o DGD rms é D·√L. Folhas de dados
    # dão o coeficiente pelo DGD médio, que passa para o rms com core.units.pmd_mean_to_rms.
    pmd_coefficient: float = 0.1e-12 / 31.62
    correlation_length: float = 50.0             # m
    enabled: bool = True

@dataclass(frozen=True)
class FiberConfig:
    length: float
    attenuation: float = 0.2e-3          # dB/m
    dispersion: float = 16e-6            # s/m^2
    n2: float = 2.6e-20                  # m^2/W
    effective_area: float = 80e-12       # m^2
    birefringence: BirefringenceConfig = field(default_factory=BirefringenceConfig)
    dispersion_slope: float | None = None

@dataclass(frozen=True)
class AmplifierConfig:
    mode: Literal["fixed_gain", "target_output_power"] = "target_output_power"
    gain_db: float | None = None
    output_power: float | None = None       # W/canal, total = N_canais x output_power
    noise_figure_db: float = 5.0
    saturation_power: float | None = None   # W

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
    fiber: FiberConfig
    amplifier: AmplifierConfig | None = None

@dataclass(frozen=True)
class LinkConfig:
    spans: tuple[SpanConfig, ...]
    booster: AmplifierConfig | None = None     # antes da fibra
    @property
    def n_spans(self): return len(self.spans)

@dataclass(frozen=True)
class MuxConfig:
    """
    Multiplexador WDM. 
    optical_filter = None: soma sem filtro.
    optical_filter != None: cada entrada passa por um filtro centrado no seu canal antes da soma.
    """
    insertion_loss_db: float = 0.0
    optical_filter: OpticalFilterConfig | None = None


@dataclass(frozen=True)
class IMDDChannel:
    index: int
    symbol_rate: float
    seed: int
    modulation: Modulation = OOK
    launch_power: float | None = None
    tx: IMDDTransmitter = field(default_factory=IMDDTransmitter)
    rx: IMDDReceiver = field(default_factory=IMDDReceiver)
    kind: Literal["imdd"] = "imdd"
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
    index: int
    symbol_rate: float
    seed: int
    modulation: Modulation = QAM16
    pol: Pol = Pol.DP
    launch_power: float | None = None
    tx: CoherentTransmitter = field(default_factory=CoherentTransmitter)
    rx: CoherentReceiver = field(default_factory=CoherentReceiver)
    kind: Literal["dcs"] = "dcs"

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


@dataclass(frozen=True)
class SystemConfig:
    channels: tuple[ChannelConfig, ...]
    link: LinkConfig
    center_frequency: float = 193.7e12
    channel_spacing: float = 75e9
    mux: MuxConfig = field(default_factory=MuxConfig)

    @property
    def n_channels(self): return len(self.channels)

    @property
    def center_wavelength(self) -> float:
        return frequency_to_wavelength(self.center_frequency)
    
    def channel_offsets(self) -> list[float]:
        """Canais simétricos em torno de center_frequency, em Hz"""
        k = [i - (self.n_channels - 1) / 2 for i in range(self.n_channels)]
        return [x * self.channel_spacing for x in k]

    @property
    def link_is_vectorial(self) -> bool:
        """
        Enlace descobre a polarização a partir dos canais.
        SP: eq. escalar.
        DP: eq. vetorial.
        """
        return any(c.pol is Pol.DP for c in self.channels)
