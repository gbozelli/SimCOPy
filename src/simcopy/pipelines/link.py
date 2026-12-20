"""Parte comum das montagens IMDD e coerente: o mux, o enlace e os tipos da montagem."""

from __future__ import annotations
import os
from ..components.link.amplifier import Amplifier
from ..components.link.fiber import Fiber
from ..components.link.wdm import Multiplexer
from ..config.resolve import Resolved, ResolvedChannel
from ..config.simulation import SimulationConfig
from ..config.system import SystemConfig

Chain = list[tuple[str, object]]                      # estagios em serie: (id, bloco)
Pipeline = list[tuple[str, object, tuple[str, ...]]]  # (id, bloco, ids das entradas)

def channel_frequency(system: SystemConfig, rc: ResolvedChannel) -> float:
    """Frequencia absoluta do canal: centro da banda + desvio do canal."""
    return system.center_frequency + rc.channel_offset

def signal_band(system: SystemConfig) -> tuple[float, float]:
    """Banda ocupada pelos canais [Hz], relativa ao centro da grade: do canal mais baixo ao mais
    alto, com uma margem de meio espacamento de canal ou de uma taxa de simbolos, a que for maior
    (cobre o lobulo principal de um sinal NRZ). E a banda em que o amplificador controlado por
    potencia mede a entrada."""
    offsets = system.channel_offsets()
    margin = max(system.channel_spacing / 2.0, max(c.symbol_rate for c in system.channels))
    return (min(offsets) - margin, max(offsets) + margin)

def build_link(system: SystemConfig, simulation: SimulationConfig) -> Chain:
    """Booster (opcional) e, para cada elemento de link.spans, a fibra e o amplificador (opcional).
    Fibra padrao + compensadora + amplificador sao dois elementos: [SMF] e [DCF + amplificador]."""
    fc, n = system.center_frequency, system.n_channels
    band = signal_band(system)
    chain: Chain = []
    if system.link.booster is not None:
        chain.append(("link.booster", Amplifier(system.link.booster, fc, n, id="link.booster",
                                                signal_band=band)))
    for k, span in enumerate(system.link.spans):
        s = f"link.span{k}"
        chain.append((f"{s}.fiber", Fiber(span.fiber, fc, id=f"{s}.fiber",
                                          max_step=simulation.ssfm_max_step,
                                          max_phase_deg=simulation.ssfm_max_phase_change_deg,
                                          local_error=simulation.ssfm_local_error,
                                          precision=simulation.precision,
                                          device=simulation.device, fft=simulation.fft,
                                          threads=simulation.threads or os.cpu_count() or 1)))
        if span.amplifier is not None:
            chain.append((f"{s}.amplifier", Amplifier(span.amplifier, fc, n,
                                                      id=f"{s}.amplifier", signal_band=band)))
    return chain

def in_series(chain: Chain, first_input: str | None) -> Pipeline:
    """Estágios em série: cada um recebe a saída do anterior, e o primeiro recebe `first_input`."""
    out, prev = [], first_input
    for sid, block in chain:
        out.append((sid, block, (prev,) if prev is not None else ()))
        prev = sid
    return out

def build_mux_and_link(system: SystemConfig, simulation: SimulationConfig, resolved: Resolved,
                       tx_ends: list[str]) -> tuple[Pipeline, str]:
    """Mux (com mais de um canal) e enlace, depois dos transmissores, cujos últimos estágios são
    `tx_ends`. Devolve os estágios e o id do último, que alimenta os receptores."""
    pipeline: Pipeline = []
    if system.n_channels > 1:
        offsets = tuple(rc.channel_offset for rc in resolved.channels)
        pipeline.append(("mux", Multiplexer(offsets, system.mux, id="mux"), tuple(tx_ends)))
        link_input = "mux"
    else:
        link_input = tx_ends[0]
    link = in_series(build_link(system, simulation), link_input)
    pipeline += link
    return pipeline, link[-1][0] if link else link_input
