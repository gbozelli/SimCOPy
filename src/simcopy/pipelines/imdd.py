"""Montagem do sistema IMDD."""

from __future__ import annotations
from dataclasses import replace
from ..components.link.power import PowerControl
from ..components.link.wdm import Demultiplexer
from ..components.measurement.meters import OOKMeter, PAMMeter
from ..components.rx.photodiode import Photodiode
from ..components.tx.bits_source import BitSource
from ..components.tx.imdd_driver import NRZDriver
from ..components.tx.mapper import Mapper
from ..components.tx.laser import DirectModulatedLaser
from ..components.tx.modulator import ExternalModulator
from ..config.resolve import Resolved, ResolvedChannel
from ..config.simulation import SimulationConfig
from ..config.channel import DirectModulation, IMDDChannel
from ..config.system import SystemConfig
from .link import Chain, Pipeline, build_mux_and_link, channel_frequency, in_series

def build_imdd_tx(channel: IMDDChannel, rc: ResolvedChannel, system: SystemConfig) -> Chain:
    """Bits -> niveis -> sinal eletrico -> campo optico, em banda base do canal, com o desvio do canal em
    Waveform.reference_offset (quem desloca o canal para a grade e o mux)."""
    p = f"ch{channel.index}.tx"
    freq = channel_frequency(system, rc)          # h*nu do laser
    chain: Chain = [
        (f"{p}.bits", BitSource(rc.geometry, channel.seed, id=f"{p}.bits")),
        (f"{p}.mapper", Mapper(channel.modulation.name, channel.symbol_rate, channel.index,
                               id=f"{p}.mapper")),
        (f"{p}.driver", NRZDriver(channel.symbol_rate, channel.tx.driver, channel.index,
                                  id=f"{p}.driver")),
    ]
    fe = channel.tx.frontend
    if isinstance(fe, DirectModulation):
        chain.append((f"{p}.laser", DirectModulatedLaser(fe.laser, freq, fe.bias_ratio,
                                                         fe.modulation_ratio, noise=True,
                                                         channel_offset=rc.channel_offset)))
    else:
        chain.append((f"{p}.modulator", ExternalModulator(fe.laser, fe.mzm, freq,
                                                          fe.drive_amplitude,
                                                          id=f"{p}.modulator",
                                                          channel_offset=rc.channel_offset)))
    if channel.launch_power is not None:
        chain.append((f"{p}.power", PowerControl(channel.launch_power, id=f"{p}.power")))
    return chain

def build_imdd_rx(channel: IMDDChannel, rc: ResolvedChannel,
                  simulation: SimulationConfig) -> Chain:
    """Demux (se configurado) e fotodetector. As chaves de ruido tem dois donos (duvida 6): o ruido
    entra se o dispositivo e a simulacao o pedem."""
    p = f"ch{channel.index}.rx"
    chain: Chain = []
    if channel.rx.optical_filter is not None:
        chain.append((f"{p}.demux", Demultiplexer(channel.rx.optical_filter, rc.channel_offset,
                                                  channel.index, rc.geometry, id=f"{p}.demux")))
    pd = channel.rx.photodiode
    pd = replace(pd, shot_noise=pd.shot_noise and simulation.shot_noise,
                 thermal_noise_density=pd.thermal_noise_density if simulation.thermal_noise
                 else 0.0)
    chain.append((f"{p}.photodiode", Photodiode(pd, channel.symbol_rate,
                                                id=f"{p}.photodiode")))
    return chain

def build(system: SystemConfig, simulation: SimulationConfig, resolved: Resolved) -> Pipeline:
    """Transmissores -> (mux) -> enlace -> receptores, na ordem de execucao."""
    pipeline: Pipeline = []
    tx_ends = []
    for c, rc in zip(system.channels, resolved.channels):
        tx = in_series(build_imdd_tx(c, rc, system), None)
        pipeline += tx
        tx_ends.append(tx[-1][0])
    shared, link_end = build_mux_and_link(system, simulation, resolved, tx_ends)
    pipeline += shared
    for c, rc in zip(system.channels, resolved.channels):
        rx = in_series(build_imdd_rx(c, rc, simulation), link_end)
        pipeline += rx + [measure_imdd(c, rc, rx[-1][0])]
    return pipeline

def measure_imdd(channel: IMDDChannel, rc: ResolvedChannel, current: str):
    """Medidor do canal: OOK ou PAM, com a corrente `current` e os bits transmitidos."""
    sid = f"ch{channel.index}.measure"
    k, sps, guard = channel.modulation.bits_per_symbol, rc.samples_per_symbol, rc.edge_guard_symbols
    meter = (PAMMeter(k, sps, guard, id=sid) if k > 1 else OOKMeter(sps, guard, id=sid))
    return (sid, meter, (current, f"ch{channel.index}.tx.bits"))
