"""Configuração do sistema: os canais, o enlace e a grade WDM.

Reexporta as classes de 'components.py', 'channel.py' e 'link.py', para que os imports antigos
continuem valendo por um tempo.
"""

from __future__ import annotations
from dataclasses import dataclass
from simcopy.core.units import frequency_to_wavelength
from .channel import (BPSK, DCS_FORMATS, IMDD_FORMATS, OOK, PAM4, QAM16, QAM64, QPSK,
                      SQUARE_QAM_FORMATS, ChannelConfig, CoherentChannel, CoherentReceiver,
                      CoherentTransmitter, DirectModulation, ExternalModulation, IMDDChannel,
                      IMDDReceiver, IMDDTransmitter, Modulation, Pol)
from .components import (ADCConfig, CWLaserConfig, DSPConfig, ElectricalFilterConfig,
                         IQImpairments, IQMZMConfig, MZMConfig, OpticalFilterConfig,
                         PhotodiodeConfig, PolarizationBeamConfig, RateEquationLaserConfig)
from .errors import ConfigError
from .levels import advanced, basic
from .link import (AmplifierConfig, BirefringenceConfig, FiberConfig, LinkConfig, MuxConfig,
                   SpanConfig)

__all__ = [
    "BPSK",
    "DCS_FORMATS",
    "IMDD_FORMATS",
    "OOK",
    "PAM4",
    "QAM16",
    "QAM64",
    "QPSK",
    "SQUARE_QAM_FORMATS",
    "ADCConfig",
    "AmplifierConfig",
    "BirefringenceConfig",
    "CWLaserConfig",
    "ChannelConfig",
    "CoherentChannel",
    "CoherentReceiver",
    "CoherentTransmitter",
    "ConfigError",
    "DSPConfig",
    "DirectModulation",
    "ElectricalFilterConfig",
    "ExternalModulation",
    "FiberConfig",
    "IMDDChannel",
    "IMDDReceiver",
    "IMDDTransmitter",
    "IQImpairments",
    "IQMZMConfig",
    "LinkConfig",
    "MZMConfig",
    "Modulation",
    "MuxConfig",
    "OpticalFilterConfig",
    "PhotodiodeConfig",
    "Pol",
    "PolarizationBeamConfig",
    "RateEquationLaserConfig",
    "SpanConfig",
    "SystemConfig",
]

@dataclass(frozen=True)
class SystemConfig:
    channels: tuple[ChannelConfig, ...] = basic()
    link: LinkConfig = basic()
    center_frequency: float = basic(193.7e12)
    channel_spacing: float = basic(75e9)
    mux: MuxConfig = advanced(factory=MuxConfig)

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
