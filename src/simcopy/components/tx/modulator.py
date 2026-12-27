"""Modulador externo do transmissor IMDD: laser de onda contínua e MZM em push-pull."""
from __future__ import annotations
from dataclasses import dataclass, replace
from typing import ClassVar
from ...config.components import CWLaserConfig, MZMConfig
from ...core.context import SimContext
from ...core.signal import Domain, Signal
from ...kernels.common.filters import apply_response, lowpass_response
from ...kernels.tx.modulator import mzm_field, push_pull
from .laser import TX_LASER_RNG_ROLE, CWLaser

def arm_amplitudes(insertion_loss_db: float, extinction_ratio_db: float) -> tuple[float, float]:
    """Amplitudes (a1, a2) dos braços para a perda de inserção e a razão de extinção [dB]."""
    total = 10.0 ** (-insertion_loss_db / 20.0)
    diff = total * 10.0 ** (-extinction_ratio_db / 20.0)
    return 0.5 * (total + diff), 0.5 * (total - diff)

@dataclass(frozen=True)
class ExternalModulator:
    """Sinal elétrico em [0, 1] -> campo óptico (2, N), na polarização X."""
    laser: CWLaserConfig
    mzm: MZMConfig
    frequency: float                  # frequência absoluta do canal [Hz]
    drive_amplitude: float            # pico por braço / V_pi
    id: str = "tx.modulator"
    channel_offset: float = 0.0       # desvio do canal em relação ao centro da banda [Hz]
    output_unit: ClassVar[str] = "sqrt(W)"

    def __call__(self, x: Signal, ctx: SimContext) -> Signal:
        x.require(Domain.ELECTRICAL, self.id)
        carrier = CWLaser(self.laser, self.frequency, TX_LASER_RNG_ROLE,
                          channel_offset=self.channel_offset)(x, ctx)
        m = self.mzm
        v = self.drive_amplitude * m.vpi * (2.0 * x.samples[0].real - 1.0)
        if m.s21_bandwidth is not None:
            v = apply_response(v, lowpass_response(x.grid.freq, m.s21_bandwidth, "bessel",
                                                   m.s21_order), ctx.device)
        v1, v2 = push_pull(v, m.vbias)
        a1, a2 = arm_amplitudes(m.insertion_loss_db, m.extinction_ratio_db)
        return replace(carrier, samples=mzm_field(carrier.samples, v1, v2, m.vpi, a1, a2),
                       symbol_rate=x.symbol_rate)
