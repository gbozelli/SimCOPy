"""Lasers do transmissor: onda contínua e modulação direta."""

from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from ...config.components import CWLaserConfig, RateEquationLaserConfig
from ...config.resolve import ResolvedRateEquationLaser, resolve_rate_equation_laser
from ...core.context import SimContext
from ...core.signal import Domain, Signal, SignalError
from ...core.units import facet_power
from ...kernels.tx.laser.cw import cw_field
from ...kernels.tx.laser.rate_equations import (MAX_SUBSTEP, RateEquationParams, derivatives,
                                                integrate, steady_state)

# Chaves dos sorteios dos lasers do transmissor, por canal
TX_LASER_RNG_ROLE = "tx_laser_phase"
DML_RNG_ROLE = "tx_laser_noise"

def rate_equation_params(cfg: RateEquationLaserConfig,
                         r: ResolvedRateEquationLaser) -> RateEquationParams:
    """Números que o kernel recebe: configuração mais grandezas derivadas."""
    return RateEquationParams(
        gain_coefficient=r.gain_coefficient, transparency_density=cfg.transparency_density,
        photon_lifetime=r.photon_lifetime, carrier_lifetime=cfg.carrier_lifetime,
        volume=r.volume, spontaneous_emission_rate=r.spontaneous_emission_rate,
        gain_compression=cfg.gain_compression,
        linewidth_enhancement=cfg.linewidth_enhancement)

def _rng(x: Signal, ctx: SimContext, role: str, who: str) -> np.random.Generator:
    if x.channel_id is None:
        raise SignalError(f"{who} precisa de channel_id para sortear o ruido "
                          f"(ctx.rng_for(canal, '{role}')).")
    return ctx.rng_for(x.channel_id, role)

def _optical(x: Signal, field_x: np.ndarray, channel_offset: float) -> Signal:
    samples = np.zeros((2, field_x.size), dtype=complex)
    samples[0] = field_x
    return Signal(samples=samples, grid=x.grid, domain=Domain.OPTICAL,
                  geometry=x.geometry, symbol_rate=x.symbol_rate,
                  reference_offset=channel_offset, channel_id=x.channel_id)

@dataclass(frozen=True)
class CWLaser:
    """Laser de onda contínua. A entrada só dá a grade e o canal."""
    laser: CWLaserConfig
    frequency: float                  # frequência absoluta do canal [Hz]
    rng_role: str                     # chave do sorteio do ruído de fase
    frequency_offset: float = 0.0     # desvio do laser em relação ao canal [Hz]
    channel_offset: float = 0.0       # desvio do canal em relação ao centro da banda [Hz]

    def __call__(self, x: Signal, ctx: SimContext) -> Signal:
        rng = _rng(x, ctx, self.rng_role, "CWLaser")
        field_x = cw_field(x.grid.n_samples, x.grid.dt, self.laser.power,
                           self.laser.linewidth, self.frequency_offset, rng)
        return _optical(x, field_x, self.channel_offset)

@dataclass(frozen=True)
class DirectModulatedLaser:
    """Laser de modulação direta: sinal elétrico -> corrente -> equações de taxa -> campo (2, N)."""
    laser: RateEquationLaserConfig
    frequency: float                  # frequência absoluta do canal [Hz]
    bias_ratio: float                 # I_b/I_th
    modulation_ratio: float           # I_m/I_th
    noise: bool
    max_step: float = MAX_SUBSTEP     # subpasso máximo do integrador [s]
    channel_offset: float = 0.0       # desvio do canal em relação ao centro da banda [Hz]

    def current(self, x: Signal) -> np.ndarray:
        """Corrente de acionamento I(t) [A] para o sinal elétrico x."""
        i_th = resolve_rate_equation_laser(self.laser, self.frequency).threshold_current
        return i_th * (self.bias_ratio + self.modulation_ratio * x.samples[0].real)

    def __call__(self, x: Signal, ctx: SimContext) -> Signal:
        x.require(Domain.ELECTRICAL, "DirectModulatedLaser")
        r = resolve_rate_equation_laser(self.laser, self.frequency)
        p = rate_equation_params(self.laser, r)
        current = self.current(x)
        n0, s0 = steady_state(current[0], p)
        rng, phi0 = None, 0.0
        if self.noise:
            rng = _rng(x, ctx, DML_RNG_ROLE, "DirectModulatedLaser")
            phi0 = rng.uniform(0.0, 2 * np.pi)
        _, s, phi = integrate(current, x.grid.dt, p, n0, s0, phi0=phi0,
                              max_step=self.max_step, rng=rng)
        pe = facet_power(s, r.volume, r.group_velocity, self.laser.mirror_loss, r.photon_energy)
        i_b = r.threshold_current * self.bias_ratio
        n_b, s_b = steady_state(i_b, p)
        w_b = derivatives(n_b, s_b, i_b, p)[2]
        phi_rel = phi - w_b * x.grid.dt * np.arange(phi.size)
        return _optical(x, np.sqrt(pe) * np.exp(-1j * phi_rel), self.channel_offset)
