"""Montagem do sistema coerente digital."""

from __future__ import annotations
from dataclasses import replace
from ..components.link.polarization import PolarizationBeamCombiner, PolarizationBeamSplitter
from ..components.link.power import PowerControl
from ..components.link.wdm import Demultiplexer
from ..components.measurement.aligner import TransmittedAligner
from ..components.measurement.meters import (BlindMeter, CoherentMeter, InformationMeter,
                                             SymbolMeter)
from ..components.rx.adc import ADC, BlindReceiver
from ..components.rx.coherent import CoherentFrontEnd, LockedLocalOscillator
from ..components.rx.data_aided import DataAidedReceiver
from ..components.rx.demapper import Demapper
from ..components.rx.dsp import DispersionCompensator, FrequencyOffsetCompensator, MatchedFilter
from ..components.tx.bits_source import BitSource
from ..components.tx.iq_driver import NyquistDriver
from ..components.tx.mapper import Mapper
from ..components.tx.iq_modulator import IQModulator
from ..components.tx.laser import TX_LASER_RNG_ROLE, CWLaser
from ..config.resolve import Resolved, ResolvedChannel
from ..config.simulation import SimulationConfig
from ..config.channel import CoherentChannel
from ..config.components import OpticalFilterConfig
from ..config.system import SystemConfig
from .link import Pipeline, build_mux_and_link, channel_frequency

LO_RNG_ROLE = "lo_laser_phase"

def build_coherent_tx(channel: CoherentChannel, rc: ResolvedChannel,
                      system: SystemConfig) -> Pipeline:
    """Bits -> simbolos -> I(t) + i*Q(t) -> campo optico, em banda base do canal
    (Signal.reference_offset = desvio)."""
    p = f"ch{channel.index}.tx"
    tx = channel.tx
    pipeline: Pipeline = [
        (f"{p}.bits", BitSource(rc.geometry, channel.seed, id=f"{p}.bits"), ()),
        (f"{p}.mapper", Mapper(channel.modulation.name, channel.symbol_rate, channel.index,
                               id=f"{p}.mapper"), (f"{p}.bits",)),
        (f"{p}.driver", NyquistDriver(channel.symbol_rate, tx.rolloff, tx.pulse, channel.index,
                                      id=f"{p}.driver"), (f"{p}.mapper",)),
        (f"{p}.laser", CWLaser(tx.laser, channel_frequency(system, rc), TX_LASER_RNG_ROLE,
                               channel_offset=rc.channel_offset),
         (f"{p}.driver",)),
        (f"{p}.modulator", IQModulator(tx.mzm, tx.iq, tx.drive_depth, tx.predistortion,
                                       id=f"{p}.modulator"), (f"{p}.laser", f"{p}.driver")),
    ]
    last = f"{p}.modulator"
    if channel.pol.n_pol == 2:
        pipeline.append((f"{p}.pbc", PolarizationBeamCombiner(tx.pbc, id=f"{p}.pbc"), (last,)))
        last = f"{p}.pbc"
    if channel.launch_power is not None:
        pipeline.append((f"{p}.power", PowerControl(channel.launch_power, id=f"{p}.power"),
                         (last,)))
    return pipeline

def build_coherent_rx(channel: CoherentChannel, rc: ResolvedChannel, system: SystemConfig,
                      simulation: SimulationConfig, resolved: Resolved, signal: str) -> Pipeline:
    """Filtro do canal (com mais de um canal), oscilador local, receptor e os blocos do DSP.
    `signal` e o id do estagio que entrega o sinal optico. As chaves de ruido tem dois donos, como
    no IMDD: o dispositivo e a simulacao."""
    p = f"ch{channel.index}.rx"
    rx = channel.rx
    pipeline: Pipeline = []
    if system.n_channels > 1:
        optical = OpticalFilterConfig(bandwidth=rx.optical_bandwidth, filter_type="supergaussian",
                                      filter_order=rx.optical_filter_order)
        pipeline.append((f"{p}.demux", Demultiplexer(optical, rc.channel_offset, channel.index, rc.geometry,
                                                     id=f"{p}.demux"), (signal,)))
        signal = f"{p}.demux"
    if channel.pol.n_pol == 2:
        pipeline.append((f"{p}.pbs", PolarizationBeamSplitter(rx.pbs, id=f"{p}.pbs"), (signal,)))
        signal = f"{p}.pbs"
    # depois do mux o campo esta referenciado ao centro da banda: o oscilador local vai para a
    # frequencia do canal. Com um canal so, rc.channel_offset = 0.
    lo_frequency = rc.channel_offset + rx.lo_frequency_offset
    if rx.lo_source == "tx_laser":
        lo = (f"{p}.lo", LockedLocalOscillator(rx.lo.power, lo_frequency, id=f"{p}.lo"),
              (f"ch{channel.index}.tx.laser",))
    else:
        lo = (f"{p}.lo", CWLaser(rx.lo, channel_frequency(system, rc),
                                 frequency_offset=lo_frequency, rng_role=LO_RNG_ROLE,
                                 channel_offset=rc.channel_offset), (signal,))
    pd = rx.photodiode
    pd = replace(pd, shot_noise=pd.shot_noise and simulation.shot_noise,
                 thermal_noise_density=pd.thermal_noise_density if simulation.thermal_noise
                 else 0.0)
    pipeline += [lo, (f"{p}.frontend", CoherentFrontEnd(pd, channel.symbol_rate, id=f"{p}.frontend",
                                                        n_pol=channel.pol.n_pol),
                      (signal, f"{p}.lo"))]
    dsp, last = rx.dsp, f"{p}.frontend"
    tx, name, guard = f"ch{channel.index}.tx", channel.modulation.name, rc.edge_guard_symbols
    measure = f"ch{channel.index}.measure"
    information = _information(simulation, channel, rc)
    if dsp is None:
        pipeline += information(last)
        pipeline.append((measure, CoherentMeter(name, rc.samples_per_symbol, guard, id=measure),
                         (last, f"{tx}.bits")))
        return pipeline
    if dsp.cd_compensation:
        beta2_length = sum(f.beta2 * s.fiber.length
                           for f, s in zip(resolved.fibers, system.link.spans))
        beta3_length = sum(f.beta3 * s.fiber.length
                           for f, s in zip(resolved.fibers, system.link.spans))
        pipeline.append((f"{p}.cd", DispersionCompensator(beta2_length, lo_frequency,
                                                          id=f"{p}.cd",
                                                          beta3_length=beta3_length), (last,)))
        last = f"{p}.cd"
    if dsp.frequency_offset:
        pipeline.append((f"{p}.frequency", FrequencyOffsetCompensator(channel.symbol_rate,
                                                                      id=f"{p}.frequency"),
                         (last,)))
        last = f"{p}.frequency"
    if dsp.matched_filter and channel.tx.pulse == "root_raised_cosine":
        pipeline.append((f"{p}.filter", MatchedFilter(channel.symbol_rate, channel.tx.rolloff,
                                                      id=f"{p}.filter"), (last,)))
        last = f"{p}.filter"
    if dsp.mode == "blind":
        # DSP cego: ADC (2 amostras por simbolo, quantizado) e o receptor cego, que nao usa os
        # dados. O casamento com os dados (polarizacao, atraso, giro) e da medida.
        pipeline += [
            (f"{p}.adc", ADC(rx.adc, channel.symbol_rate, id=f"{p}.adc"), (last,)),
            (f"{p}.dsp", BlindReceiver(name, dsp, id=f"{p}.dsp"), (f"{p}.adc",)),
            (f"{p}.aligner", TransmittedAligner(name, guard, id=f"{p}.aligner"),
             (f"{p}.dsp", f"{tx}.mapper")),
            (f"{p}.demapper", Demapper(name, id=f"{p}.demapper"), (f"{p}.aligner",)),
            *information(f"{p}.aligner"),
            (measure, BlindMeter(name, guard, id=measure), (f"{p}.dsp", f"{tx}.bits")),
        ]
        return pipeline
    pipeline += [
        (f"{p}.dsp", DataAidedReceiver(rc.samples_per_symbol, guard, dsp, id=f"{p}.dsp"),
         (last, f"{tx}.mapper")),
        (f"{p}.demapper", Demapper(name, id=f"{p}.demapper"), (f"{p}.dsp",)),
        *information(f"{p}.dsp"),
        (measure, SymbolMeter(name, rc.samples_per_symbol, guard, id=measure),
         (f"{p}.dsp", f"{tx}.bits", last)),
    ]
    return pipeline

def _information(simulation: SimulationConfig, channel, rc):
    """Estágio da MI e da GMI ('chN.information'), antes do medidor do canal, a partir dos
    símbolos alinhados (ou da corrente, sem DSP). Vazio se a simulação não pedir."""
    sid = f"ch{channel.index}.information"
    meter = InformationMeter(channel.modulation.name, rc.samples_per_symbol,
                             rc.edge_guard_symbols, id=sid)
    def stages(source: str) -> list:
        if not simulation.mutual_information:
            return []
        return [(sid, meter, (source, f"ch{channel.index}.tx.bits"))]
    return stages

def build(system: SystemConfig, simulation: SimulationConfig, resolved: Resolved) -> Pipeline:
    """Transmissores -> (mux) -> enlace -> receptores, na ordem de execucao."""
    pipeline: Pipeline = []
    tx_ends = []
    for c, rc in zip(system.channels, resolved.channels):
        tx = build_coherent_tx(c, rc, system)
        pipeline += tx
        tx_ends.append(tx[-1][0])
    shared, link_end = build_mux_and_link(system, simulation, resolved, tx_ends)
    pipeline += shared
    for c, rc in zip(system.channels, resolved.channels):
        pipeline += build_coherent_rx(c, rc, system, simulation, resolved, link_end)
    return pipeline
