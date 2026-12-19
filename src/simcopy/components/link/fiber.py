"""
Fibra.
A configuração e a frequência central vem no construtor.
O bloco calcula variáveis derivadas com 'resolve_fiber'.
"""
from __future__ import annotations
import warnings
from dataclasses import dataclass
from functools import cached_property
from typing import ClassVar
from ...config.resolve import ResolvedFiber, resolve_fiber
from ...config.link import FiberConfig
from ...core.context import SimContext
from ...core.signal import Domain, Signal
from ...kernels.link.fiber.ssfm import FiberKernelParams, propagate

# Com PMD, a fibra é dividida, no mínimo, por esse numero de passos
PMD_MIN_STEPS = 10

def fiber_kernel_params(cfg: FiberConfig, r: ResolvedFiber) -> FiberKernelParams:
    """Números que o kernel recebe: entradas da configuracao + grandezas do resolve."""
    b = cfg.birefringence
    return FiberKernelParams(
        length=cfg.length, beta2=r.beta2, gamma=r.gamma, alpha_np=r.alpha_np,
        pmd_coefficient=b.pmd_coefficient if b.enabled else 0.0,
        correlation_length=b.correlation_length, beta3=r.beta3)

@dataclass(frozen=True)
class Fiber:
    """Configuração para propagação pelo SSFM."""
    fiber: FiberConfig
    frequency: float                  # frequencia central da banda [Hz] (beta2, gamma)
    id: str                           # chave do sorteio da PMD
    max_step: float                   # passo maximo do SSFM [m] (SimulationConfig.ssfm_max_step)
    max_phase_deg: float              # SimulationConfig.ssfm_max_phase_change_deg
    local_error: float | None         # SimulationConfig.ssfm_local_error
    precision: str = "double"         # SimulationConfig.precision: "double" ou "single"
    device: str = "cpu"               # SimulationConfig.device: "cpu" ou "gpu"
    fft: str = "numpy"                # SimulationConfig.fft: "numpy" ou "mkl"
    threads: int = 1                  # threads da FFT no processador (SimulationConfig.threads)
    output_unit: ClassVar[str] = "sqrt(W)"

    @cached_property
    def params(self) -> FiberKernelParams:
        return fiber_kernel_params(self.fiber, resolve_fiber(self.fiber, self.frequency))

    def _pmd(self, x: Signal, ctx: SimContext):
        """
        Gerador aleatório da PMD.
        Com PMD: um gerador de números aleatórios e o passo máximo do SSFM.
        Sem PMD: None e o passo máximo do SSFM.
        """
        p = self.params
        if p.pmd_coefficient > 0 and x.n_pol == 1:
            warnings.warn(f"{self.id}: PMD ligada, mas o campo tem uma polarizacao so, (1, N), e "
                          f"passa pela fibra sem PMD. Use um campo (2, N) ou desligue a PMD "
                          f"(birefringence.enabled = False).", stacklevel=3)
        if x.n_pol == 2 and p.pmd_coefficient > 0:
            return ctx.rng_for(self.id, "pmd"), min(self.max_step, p.length / PMD_MIN_STEPS)
        return None, self.max_step

    def __call__(self, x: Signal, ctx: SimContext) -> Signal:
        x.require(Domain.OPTICAL, self.id)
        rng, max_step = self._pmd(x, ctx)
        u = propagate(x.samples, x.grid.omega, self.params, rng, max_step=max_step,
                      max_phase_deg=self.max_phase_deg, local_error=self.local_error,
                      precision=self.precision, device=self.device, fft=self.fft,
                      threads=self.threads)
        return x.with_samples(u.astype(complex, copy=False))

    def along(self, x: Signal, ctx: SimContext, positions) -> list[Signal]:
        """
        O sinal em cada ponto de positions [m] numa única propagação.
        Serve para ver a evolução ao longo do sinal sem propagar de novo a cada posição.
        """
        x.require(Domain.OPTICAL, self.id)
        rng, max_step = self._pmd(x, ctx)
        _, fields = propagate(x.samples, x.grid.omega, self.params, rng, max_step=max_step,
                              max_phase_deg=self.max_phase_deg, positions=positions,
                              local_error=self.local_error, precision=self.precision,
                              device=self.device, fft=self.fft, threads=self.threads)
        return [x.with_samples(f.astype(complex, copy=False)) for f in fields]
