"""Carregamento de configurações globais da simulação"""

from __future__ import annotations
from dataclasses import dataclass
from .system import ConfigError

@dataclass(frozen=True)
class SimulationConfig:
    sampling_rate: float
    simulation_window: float              # s
    root_seed: int = 0
    ssfm_max_step: float = 5e3            # m
    ssfm_max_phase_change_deg: float = 0.5
    # tolerância do método do erro local; None = passo pela fase não linear
    ssfm_local_error: float | None = None
    force_power_of_two: bool = True
    broadening_margin: float = 1.2  # multiplica a borda da grade WDM
    shot_noise: bool = True
    thermal_noise: bool = True
    mutual_information: bool = True  # MI e GMI dos canais coerentes ('chN.information')

    def __post_init__(self):
        if self.ssfm_local_error is not None and self.ssfm_local_error <= 0:
            raise ConfigError("simulation: ssfm_local_error tem de ser positivo (ou ausente).")

    @classmethod
    def from_symbols(cls, symbol_rate: float, samples_per_symbol: int,
                     n_symbols: int, **kw) -> "SimulationConfig":
        return cls.from_channels((symbol_rate,), samples_per_symbol, n_symbols, **kw)

    @classmethod
    def from_channels(cls, symbol_rates, samples_per_symbol: int,
                      n_symbols: int, **kw) -> "SimulationConfig":
        """
        A taxa de amostragem dá `samples_per_symbol` ao canal mais rápido, e a janela dá
        `n_symbols` ao canal mais lento. A ordem dos canais não muda nada.
        """
        rates = [float(r) for r in symbol_rates]
        return cls(sampling_rate=max(rates) * samples_per_symbol,
                   simulation_window=n_symbols / min(rates), **kw)
