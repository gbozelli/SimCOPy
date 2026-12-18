"""
O sinal e a grade em que ele está:
- TimeGrid: taxa de amostragem e número de amostras. A grade da simulação é a de quase todo o
  sistema; o ADC e os blocos de símbolos montam a sua,
- Signal: amostras complexas numa grade, elétricas ou ópticas. "Está na grade da simulação" é
  `x.grid == ctx.grid`; uma amostra por símbolo é `x.samples_per_symbol == 1`,
- Bits: os bits de cada polarização, sem grade.
Os dois sinais guardam uma SignalGeometry com os tamanhos do canal (composição, não herança).
O campo `domain` é só metadado, para conferir a entrada de cada bloco e escolher a visualização;
ele nunca escolhe a física dentro de uma função.
"""
from __future__ import annotations
from dataclasses import dataclass, replace
from enum import Enum
from functools import cached_property
import numpy as np

def samples_per_symbol(sampling_rate: float, symbol_rate: float) -> int:
    """Amostras por símbolo de um canal na grade: a razão arredondada, pelo menos 1. Um canal
    mais rápido que a grade segue até a validação, que o recusa pela regra de Nyquist."""
    return max(1, int(round(sampling_rate / symbol_rate)))

@dataclass(frozen=True)
class TimeGrid:
    sampling_rate: float
    n_samples: int
    # toda simulação começa em t=0, a menos que seja explicitamente especificado
    t0: float = 0.0

    def __post_init__(self):
        if self.sampling_rate <= 0: raise ValueError("sampling_rate deve ser positiva")
        if self.n_samples <= 0:     raise ValueError("n_samples deve ser positivo")

    @property
    def dt(self):
        return 1.0 / self.sampling_rate
    @property
    def duration(self):
        return self.n_samples * self.dt

    @cached_property
    def time(self):
        return self.t0 + np.arange(self.n_samples) * self.dt
    @cached_property
    def freq(self):
        return np.fft.fftfreq(self.n_samples, self.dt)
    @cached_property
    def omega(self):
        return 2.0 * np.pi * self.freq
    @cached_property
    def optical_frequency(self):
        # Frequencia óptica relativa. Convenção do Agrawal: a componente +f da envoltória está na
        # frequência óptica f_ref - f, com f_ref a referência da envoltória, logo a frequência
        # óptica relativa é -f
        # Positivo = azul, Negativo = vermelho
        return -self.freq

class Domain(Enum):
    # somente verificação
    ELECTRICAL = "electrical"
    OPTICAL = "optical"

class SignalError(ValueError): pass

@dataclass(frozen=True)
class SignalGeometry:
    """
    Tamanhos do sinal de um canal: símbolos, bits por símbolo, amostras por símbolo e
    polarizações. Os sinais guardam uma SignalGeometry; nenhum deles herda dela.
    `samples_per_symbol` é o da grade do sinal: na grade da simulação, 16, por exemplo; na saída
    do ADC, o do DSP (2); nos símbolos, 1.
    """
    # sinais mapeados
    n_symbols: int
    bits_per_symbol: int
    # sinais amostrados
    samples_per_symbol: int
    # sinais ópticos ou elétricos
    n_pol: int

    def __post_init__(self):
        if self.n_pol not in (1, 2):
            raise SignalError(f"n_pol deve ser 1 ou 2, recebido {self.n_pol}")
        if self.samples_per_symbol < 1:
            raise SignalError("samples_per_symbol deve ser inteiro >= 1 ([D-4])")

    @property
    def n_bits(self):
        return self.n_symbols * self.bits_per_symbol * self.n_pol
    @property
    def n_samples(self):
        return self.n_symbols * self.samples_per_symbol

@dataclass(frozen=True)
class Bits:
    """Bits de cada polarização, (n_pol, n_bits / n_pol). Saem do BitSource, entram no mapeador e
    no medidor, e saem do demapeador."""

    data: np.ndarray
    geometry: SignalGeometry
    def __post_init__(self):
        expected = (self.geometry.n_pol, self.geometry.n_bits // self.geometry.n_pol)
        if self.data.shape != expected:
            raise SignalError(f"Bits: esperado {expected}, recebido {self.data.shape}")

@dataclass(frozen=True)
class Signal:
    """
    Amostras complexas (n_pol, grid.n_samples) numa grade, ópticas ou elétricas. Na grade da
    simulação, do acionamento ao receptor; numa grade própria, os símbolos do mapeador e a saída
    do ADC e do DSP.
    `symbol_rate` fica guardada porque, na grade da simulação, as amostras por símbolo são
    arredondadas. No campo agregado de vários canais, depois do mux, ela é None.
    """
    samples: np.ndarray
    grid: TimeGrid
    domain: Domain
    geometry: SignalGeometry
    symbol_rate: float | None = None
    # Posição da referência da envoltória em relação à frequência central [Hz]. No transmissor é
    # o desvio do canal; depois do mux é 0, e continua 0 depois do demux, com o canal fora do 0 Hz.
    reference_offset: float = 0.0
    # bits do ADC; None = sem quantização. A quantização é do bloco ADC, não da classe.
    resolution_bits: int | None = None
    channel_id: int | None = None

    def __post_init__(self):
        if self.samples.ndim != 2 or self.samples.shape[0] not in (1, 2):
            raise SignalError(f"esperado (1|2, N), recebido {self.samples.shape}")
        if self.samples.shape[1] != self.grid.n_samples:
            raise SignalError(f"{self.samples.shape[1]} amostras nao batem com a "
                              f"grade ({self.grid.n_samples})")
        if not np.iscomplexobj(self.samples):
            raise SignalError("samples devem ser complexos")
        if self.symbol_rate is not None and self.symbol_rate <= 0:
            raise SignalError("symbol_rate deve ser positiva")
        if self.resolution_bits is not None and self.resolution_bits < 1:
            raise SignalError("resolution_bits deve ser >= 1, ou None (sem quantização)")

    @classmethod
    def at_rate(cls, samples, symbol_rate: float, geometry: SignalGeometry,
                **kw) -> Signal:
        """Sinal elétrico numa grade própria, de `geometry.samples_per_symbol` amostras por
        símbolo: os símbolos e a saída do ADC e do DSP."""
        if symbol_rate <= 0:
            raise SignalError("symbol_rate deve ser positiva")
        samples = np.asarray(samples)
        grid = TimeGrid(geometry.samples_per_symbol * symbol_rate, samples.shape[-1])
        return cls(samples=samples, grid=grid, domain=Domain.ELECTRICAL, geometry=geometry,
                   symbol_rate=symbol_rate, **kw)

    @property
    def n_pol(self):
        return self.samples.shape[0]

    @property
    def samples_per_symbol(self) -> int:
        return self.geometry.samples_per_symbol

    @property
    def sampling_rate(self) -> float:
        return self.grid.sampling_rate

    @property
    def power(self):
        """Potência média de todas as polarizações"""
        return float(np.sum(np.mean(np.abs(self.samples) ** 2, axis=1)))

    def with_samples(self, samples):
        """Retorna uma cópia do sinal com os novos samples"""
        return replace(self, samples=samples)

    def require(self, domain, who):
        """Confere o sinal no bloco correspondente"""
        if self.domain is not domain:
            raise SignalError(f"{who} espera entrada {domain.value}, "
                              f"recebeu {self.domain.value}")

    def symbol_samples(self, offset: int = 0) -> np.ndarray:
        """Uma amostra por símbolo"""
        return self.samples[:, offset::self.samples_per_symbol]
