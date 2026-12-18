"""
Quatro representações do sinal, com dtypes e comprimentos diferentes:
- Bits: os bits de cada polarização,
- Symbols: os símbolos de cada polarização (sem uso hoje),
- Waveform: o sinal amostrado na grade da simulação, elétrico ou óptico,
- DigitalSignal: o sinal na taxa do DSP, fora da grade, depois do ADC.
Cada uma guarda uma SignalGeometry com os tamanhos do canal (composição, não herança).
O campo `domain` do Waveform é só metadado, para conferir a entrada de cada bloco e escolher a
visualização; ele nunca escolhe a física dentro de uma função.
"""
from __future__ import annotations
from dataclasses import dataclass, replace
from enum import Enum
import numpy as np
from .grid import TimeGrid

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
    `samples_per_symbol` depende de quem a guarda: no Waveform é o da grade da simulação (16, por
    exemplo), e no DigitalSignal é o do DSP (2, ou 1 depois do receptor cego).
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
    """Bits de cada polarização, (n_pol, n_bits / n_pol). Saem do BitSource, entram no driver e
    são a referência da contagem de erros."""

    data: np.ndarray
    geometry: SignalGeometry
    def __post_init__(self):
        expected = (self.geometry.n_pol, self.geometry.n_bits // self.geometry.n_pol)
        if self.data.shape != expected:
            raise SignalError(f"Bits: esperado {expected}, recebido {self.data.shape}")

@dataclass(frozen=True)
class Symbols:
    """Símbolos de cada polarização, (n_pol, n_symbols). Sem uso hoje."""
    data: np.ndarray
    geometry: SignalGeometry
    def __post_init__(self):
        expected = (self.geometry.n_pol, self.geometry.n_symbols)
        if self.data.shape != expected:
            raise SignalError(f"Symbols: esperado {expected}, recebido {self.data.shape}")

@dataclass(frozen=True)
class Waveform:
    """
    Sinal amostrado complexo na grade da simulação, óptico ou elétrico. É o sinal de quase todo
    o sistema: do driver ao receptor, inclusive no DSP com símbolos conhecidos.
    """
    samples: np.ndarray
    grid: TimeGrid
    domain: Domain
    geometry: SignalGeometry
    # Posição da referência da envoltória em relação à frequência central [Hz]. No transmissor é
    # o desvio do canal; depois do mux é 0, e continua 0 depois do demux, com o canal fora do 0 Hz.
    reference_offset: float = 0.0
    channel_id: int | None = None

    def __post_init__(self):
        if self.samples.ndim != 2 or self.samples.shape[0] not in (1, 2):
            raise SignalError(f"esperado (1|2, N), recebido {self.samples.shape}")
        if self.samples.shape[1] != self.grid.n_samples:
            # todo sinal deve ter o mesmo número de amostras da grade
            raise SignalError(f"{self.samples.shape[1]} amostras nao batem com a "
                              f"grade ({self.grid.n_samples})")
        if not np.iscomplexobj(self.samples):
            raise SignalError("samples devem ser complexos")

    @property
    def n_pol(self):
        return self.samples.shape[0]

    @property
    def power(self):
        """Potência média de todas as polarizações"""
        return float(np.sum(np.mean(np.abs(self.samples) ** 2, axis=1)))

    def with_samples(self, samples):
        """Retorna uma cópia de Waveform com os novos samples"""
        return replace(self, samples=samples)

    def require(self, domain, who):
        """Confere o sinal no bloco correspondente"""
        if self.domain is not domain:
            raise SignalError(f"{who} espera entrada {domain.value}, "
                              f"recebeu {self.domain.value}")


@dataclass(frozen=True)
class DigitalSignal:
    """
    O sinal na taxa do DSP: a saída do ADC e a do receptor cego (modo cego do coerente). Fica fora
    da grade da simulação, com taxa própria, e não tem `reference_offset`: está em banda base.
    A quantização é feita pelo bloco ADC, não por um método da classe. `resolution_bits` só
    registra se o sinal já foi quantizado.
    """
    samples: np.ndarray                   # (n_pol, n_symbols * samples_per_symbol)
    symbol_rate: float
    geometry: SignalGeometry              # taxa do DSP
    resolution_bits: int | None = None
    channel_id: int | None = None

    def __post_init__(self):
        exp = (self.geometry.n_pol, self.geometry.n_samples)
        if self.samples.shape != exp:
            raise SignalError(f"DigitalSignal: esperado {exp}, recebido "
                              f"{self.samples.shape}")
        if not np.iscomplexobj(self.samples):
            raise SignalError("samples deve ser complexo (I + jQ)")
        if self.symbol_rate <= 0:
            raise SignalError("symbol_rate deve ser positiva")
        if self.resolution_bits is not None and self.resolution_bits < 1:
            raise SignalError("resolution_bits deve ser >= 1, ou None (sem quantização)")

    @property
    def samples_per_symbol(self) -> int:
        return self.geometry.samples_per_symbol

    @property
    def sampling_rate(self) -> float:
        """Taxa do DSP, derivada. Não é a sampling_rate global da simulação."""
        return self.samples_per_symbol * self.symbol_rate

    @property
    def n_pol(self) -> int:
        return self.samples.shape[0]

    def symbol_samples(self, offset: int = 0) -> np.ndarray:
        """Uma amostra por símbolo"""
        return self.samples[:, offset::self.samples_per_symbol]
