"""Carregamento de configurações globais da simulação"""

from __future__ import annotations
from dataclasses import dataclass
from typing import Literal
from .system import ConfigError
from .levels import advanced, development

@dataclass(frozen=True)
class SimulationConfig:
    sampling_rate: float = advanced()
    simulation_window: float = advanced()    # s
    root_seed: int = advanced(0)
    ssfm_max_step: float = development(5e3)  # m
    ssfm_max_phase_change_deg: float = development(0.5)
    # tolerância do método do erro local; None = passo pela fase não linear
    ssfm_local_error: float | None = development(None)
    force_power_of_two: bool = development(True)
    broadening_margin: float = development(1.2)  # multiplica a borda da grade WDM
    shot_noise: bool = development(True)
    thermal_noise: bool = development(True)
    # MI e GMI dos canais coerentes ('chN.information')
    mutual_information: bool = advanced(True)

    # precisão do campo na fibra: "single" (complex64) é mais rápida ('kernels/README.md', ssfm)
    precision: Literal["double", "single"] = development("double")
    # onde roda a fibra: "gpu" pede o CuPy ('core/device.py')
    device: Literal["cpu", "gpu"] = development("cpu")
    # FFT da fibra no processador: "mkl" pede o mkl_fft ('core/fft.py')
    fft: Literal["numpy", "mkl"] = development("numpy")
    # índices dos canais recebidos e medidos; None = todos. Os outros só transmitem
    measured_channels: tuple[int, ...] | None = advanced(None)
    # threads para os estágios independentes (transmissores e receptores dos canais) e para as
    # polarizações na FFT da fibra; None = uma por núcleo, 1 = em sequência. O resultado é o mesmo
    threads: int | None = development(None)

    def __post_init__(self):
        if self.precision not in ("double", "single"):
            raise ConfigError(f"simulation.precision = {self.precision!r}; use 'double' ou "
                              f"'single'.")
        if self.device not in ("cpu", "gpu"):
            raise ConfigError(f"simulation.device = {self.device!r}; use 'cpu' ou 'gpu'.")
        if self.fft not in ("numpy", "mkl"):
            raise ConfigError(f"simulation.fft = {self.fft!r}; use 'numpy' ou 'mkl'.")
        if self.measured_channels is not None:
            channels = tuple(int(i) for i in self.measured_channels)
            if not channels or len(set(channels)) != len(channels):
                raise ConfigError(f"simulation.measured_channels = {list(channels)}: use índices "
                                  f"distintos, ao menos um (ou omita para medir todos).")
            object.__setattr__(self, "measured_channels", channels)
        if self.threads is not None and self.threads < 1:
            raise ConfigError(f"simulation.threads = {self.threads}: use 1 ou mais (ou omita "
                              f"para uma por núcleo).")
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
