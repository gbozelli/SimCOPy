"""Resolve as configurações derivadas."""

from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from ..core.grid import TimeGrid
from ..core.signals import SignalGeometry
from ..core.units import (beta2_from_dispersion, beta3_from_dispersion, gamma_from_n2,
                          effective_length,
                          frequency_to_wavelength, db_per_m_to_np_per_m,
                          C_LIGHT, H_PLANCK, Q_ELECTRON)
from .components import RateEquationLaserConfig
from .link import FiberConfig
from .system import SystemConfig
from .simulation import SimulationConfig

@dataclass(frozen=True)
class ResolvedChannel:
    index: int
    channel_offset: float             # desvio do canal em relação ao centro da banda [Hz]
    samples_per_symbol: int
    n_symbols: int
    geometry: SignalGeometry
    edge_guard_symbols: int           # simbolos descartados em cada borda da janela na medida

@dataclass(frozen=True)
class ResolvedFiber:
    beta2: float
    gamma: float
    alpha_np: float
    effective_length: float
    dispersion_length: float | None
    beta3: float = 0.0                # s^3/m

@dataclass(frozen=True)
class Resolved:
    grid: TimeGrid
    channels: tuple[ResolvedChannel, ...]
    fibers: tuple[ResolvedFiber, ...]
    n_samples: int
    window: float

@dataclass(frozen=True)
class ResolvedRateEquationLaser:
    volume: float                     # V = L*W*H [m^3]
    group_velocity: float             # v_g [m/s]
    photon_lifetime: float            # tau_p [s]
    gain_coefficient: float           # Gamma*v_g*sigma_g [m^3/s]
    threshold_density: float          # N_th [1/m^3]
    threshold_current: float          # I_th [A]
    spontaneous_emission_rate: float  # R_sp [1/(m^3 s)]
    photon_energy: float              # h*f [J]
    differential_efficiency: float    # eta_d
    slope_efficiency: float           # dPe/dI por faceta [W/A]

def resolve_rate_equation_laser(cfg: RateEquationLaserConfig,
                                frequency: float) -> ResolvedRateEquationLaser:
    """Grandezas derivadas do laser"""
    volume = cfg.cavity_length * cfg.cavity_width * cfg.cavity_height
    vg = C_LIGHT / cfg.group_index
    tau_p = 1.0 / (vg * (cfg.mirror_loss + cfg.internal_loss))
    gc = cfg.confinement * vg * cfg.differential_gain
    n_th = cfg.transparency_density + 1.0 / (gc * tau_p)
    i_th = Q_ELECTRON * n_th * volume / cfg.carrier_lifetime
    r_sp = cfg.spontaneous_emission_factor / (tau_p * volume)
    hf = H_PLANCK * frequency
    eta_d = cfg.mirror_loss / (cfg.mirror_loss + cfg.internal_loss)
    return ResolvedRateEquationLaser(
        volume=volume, group_velocity=vg, photon_lifetime=tau_p, gain_coefficient=gc,
        threshold_density=n_th, threshold_current=i_th, spontaneous_emission_rate=r_sp,
        photon_energy=hf, differential_efficiency=eta_d,
        slope_efficiency=hf / (2.0 * Q_ELECTRON) * eta_d)

def _next_pow2(n: int) -> int:
    return 1 << (int(n) - 1).bit_length()

def resolve_fiber(f: FiberConfig, center_frequency: float,
                  pulse_width: float | None = None) -> ResolvedFiber:
    lam = frequency_to_wavelength(center_frequency)
    b2 = beta2_from_dispersion(f.dispersion, lam)
    return ResolvedFiber(
        beta2=b2,
        gamma=gamma_from_n2(f.n2, f.effective_area, lam),
        alpha_np=db_per_m_to_np_per_m(f.attenuation),
        effective_length=effective_length(f.length, f.attenuation),
        dispersion_length=(pulse_width**2 / abs(b2)) if pulse_width else None,
        beta3=0.0 if f.dispersion_slope is None
        else beta3_from_dispersion(f.dispersion, f.dispersion_slope, lam),
    )

EDGE_SETTLING_TIME = 1e-9     # s, memoria do transmissor e dos filtros na borda da janela

def edge_guard_symbols(fibers, lengths, sampling_rate: float, symbol_rate: float) -> int:
    """
    Simbolos de cada borda da janela que a medida descarta.
    A FFT trata a janela como periódica, e pode se contaminar em até pi*|beta2|*L*fs.
    EDGE_SETTLING_TIME cobre a memória do transmissor.
    """
    spread = np.pi * sum(abs(f.beta2) * L for f, L in zip(fibers, lengths)) * sampling_rate
    return int(np.ceil((spread + EDGE_SETTLING_TIME) * symbol_rate)) + 1

def resolve(system: SystemConfig, simulation: SimulationConfig) -> Resolved:
    fs = simulation.sampling_rate
    n = int(round(simulation.simulation_window * fs))
    if simulation.force_power_of_two:            # GreatestPrimeFactorLimit = 2
        n = _next_pow2(n)
    grid = TimeGrid(sampling_rate=fs, n_samples=n)

    fibers = tuple(resolve_fiber(s.fiber, system.center_frequency)
                   for s in system.link.spans)
    lengths = [s.fiber.length for s in system.link.spans]

    offs = system.channel_offsets()
    chans = []
    for c, offset in zip(system.channels, offs):
        # Pelo menos 1: um canal mais rápido que a grade (só montando a simulação à mão) segue
        # até a validação, que o recusa pela regra de Nyquist.
        sps = max(1, int(round(fs / c.symbol_rate)))
        n_sym = n // sps                         # truncado
        chans.append(ResolvedChannel(
            index=c.index, channel_offset=offset, samples_per_symbol=sps, n_symbols=n_sym,
            geometry=SignalGeometry(n_symbols=n_sym,
                                    bits_per_symbol=c.modulation.bits_per_symbol,
                                    samples_per_symbol=sps,
                                    n_pol=c.pol.n_pol),
            edge_guard_symbols=edge_guard_symbols(fibers, lengths, fs, c.symbol_rate)))
    return Resolved(grid=grid, channels=tuple(chans), fibers=fibers,
                    n_samples=n, window=grid.duration)
