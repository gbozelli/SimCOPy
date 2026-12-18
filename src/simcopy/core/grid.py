"""Grade temporal compartilhada entre todos os sinais da simulação"""
from __future__ import annotations
from dataclasses import dataclass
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
