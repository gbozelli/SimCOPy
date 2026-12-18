""""Runner monta o pipeline, roda os estágios e mede os resultados."""
from __future__ import annotations
import dataclasses
import os
import re
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from typing import Any, Callable
import numpy as np
from ..config.io import load
from ..config.resolve import Resolved, resolve
from ..config.simulation import SimulationConfig
from ..config.system import ConfigError, SystemConfig
from ..core.context import SimContext
from ..core.units import w_to_dbm
from ..kernels.decision import PAMMeasurement, QMeasurement, measure_ook, measure_pam
from ..kernels.demodulation import (CoherentMeasurement, measure_blind, measure_coherent,
                                    measure_data_aided)
from ..validation.base import Severity, ValidationFailed, Violation
from ..validation.rules import validate
from .coherent import build as build_coherent, measured_stage
from .imdd import build as build_imdd

# Estágio que entrega o sinal medido
RX_STAGE = {"imdd": "rx.photodiode", "dcs": "rx.frontend"}
Measurement = QMeasurement | PAMMeasurement | CoherentMeasurement

def build(system: SystemConfig, simulation: SimulationConfig, resolved: Resolved):
    """
    Montagem pelo tipo dos canais.
    IMDD: pipelines/imdd.py
    DCS: pipelines/coherent.py
    """
    kinds = {c.kind for c in system.channels}
    if kinds == {"dcs"}:
        return build_coherent(system, simulation, resolved)
    if len(kinds) > 1:
        raise ConfigError(f"Canais de tipos diferentes no mesmo sistema ({sorted(kinds)}): a "
                          f"montagem cobre so IMDD ou so coerente.")
    return build_imdd(system, simulation, resolved)

@dataclass
class Stage:
    id: str
    block: Any
    output: Any                       # Sinal
    seconds: float                    # tempo de execução (0 se reaproveitado)
    reused: bool = False
    inputs: tuple[str, ...] = ()      # ids dos estágios que alimentam este (vários no mux)

@dataclass
class Result:
    system: SystemConfig
    simulation: SimulationConfig
    resolved: Resolved
    context: SimContext
    stages: list[Stage]
    metrics: dict[int, Measurement]   # por índice de canal
    violations: list[Violation] = field(default_factory=list)   # avisos da validação
    # simbolos equalizados por índice de canal
    symbols: dict[int, np.ndarray] = field(default_factory=dict)

    @property
    def ids(self) -> list[str]:
        return [s.id for s in self.stages]

    def stage(self, stage_id: str) -> Stage:
        for s in self.stages:
            if s.id == stage_id:
                return s
        raise KeyError(f"estagio {stage_id!r} nao existe; estagios: {self.ids}")

    def output(self, stage_id: str):
        """Sinal na saída do estagio."""
        return self.stage(stage_id).output

    def input(self, stage_id: str):
        """
        Sinal na entrada do estagio (saida do estagio que o alimenta).
        No mux, a entrada do primeiro canal.
        """
        st = self.stage(stage_id)
        return self.stage(st.inputs[0]).output if st.inputs else None

    def path(self, channel: int = 0) -> list[Stage]:
        """Estágios no caminho de um canal (tx e rx próprios, enlace compartilhado)"""
        return [s for s in self.stages
                if s.id.startswith(f"ch{channel}.") or not s.id.startswith("ch")]

    def received_power(self, channel: int = 0) -> float:
        """Potencia óptica media na entrada do receptor"""
        kind = next(c.kind for c in self.system.channels if c.index == channel)
        return self.input(f"ch{channel}.{RX_STAGE[kind]}").power

    def summary(self) -> str:
        lines = []
        for ch, m in self.metrics.items():
            if isinstance(m, CoherentMeasurement):
                lines.append(
                    f"canal {ch}: BER contada = {m.ber_counted:.3e} ({m.errors}/{m.n_bits}) | "
                    f"EVM = {100 * m.evm:.2f} % (SNR = {m.snr_db:.2f} dB) | Q = {m.q:.3f} | "
                    f"BER por Q = {m.ber_q:.3e} | potencia recebida = "
                    f"{w_to_dbm(self.received_power(ch)):.2f} dBm | instante = {m.delay} "
                    f"amostras | simbolos {m.first_symbol} a {m.last_symbol - 1}")
                lines[-1] += f" | MI = {m.mi:.3f}, GMI = {m.gmi:.3f} bits/simbolo"
                if m.phase_slips:
                    lines[-1] += f" | saltos de fase = {m.phase_slips}"
                if len(m.snr_db_pol) > 1:
                    lines[-1] += (f" | SER = {m.ser:.3e} | por polarizacao: SNR = "
                                  + ", ".join(f"{v:.2f}" for v in m.snr_db_pol) + " dB, BER = "
                                  + ", ".join(f"{v:.3e}" for v in m.ber_pol))
                continue
            q_db = 20 * np.log10(m.q) if np.isfinite(m.q) and m.q > 0 else float("inf")
            lines.append(
                f"canal {ch}: Q = {m.q:.3f} ({q_db:.2f} dB) | BER por Q = {m.ber_q:.3e} | "
                f"erros contados = {m.errors}/{m.n_bits} | potencia recebida = "
                f"{w_to_dbm(self.received_power(ch)):.2f} dBm | instante = {m.delay} amostras | "
                f"simbolos {m.first_symbol} a {m.last_symbol - 1}")
            if isinstance(m, PAMMeasurement):
                lines[-1] += (" | Q por olho = " + ", ".join(f"{v:.2f}" for v in m.eye_q)
                              + f" | SER = {m.ser:.3e}")
        return "\n".join(lines)

    def to_dict(self) -> dict:
        """Métricas, estagios e tempos, gravadas no formato JSON."""
        return {
            "metrics": {str(ch): {**dataclasses.asdict(m),
                                  "received_power_dbm": w_to_dbm(self.received_power(ch))}
                        for ch, m in self.metrics.items()},
            "stages": [{"id": s.id, "block": type(s.block).__name__, "inputs": list(s.inputs),
                        "seconds": s.seconds, "reused": s.reused} for s in self.stages],
            "warnings": [str(v) for v in self.violations],
            "grid": {"sampling_rate": self.resolved.grid.sampling_rate,
                     "n_samples": self.resolved.n_samples, "window": self.resolved.window},
        }

def _measure(system: SystemConfig, resolved: Resolved, stages: list[Stage]):
    """Métricas e símbolos equalizados por canal."""
    by_id = {s.id: s.output for s in stages}
    out, symbols = {}, {}
    for c, rc in zip(system.channels, resolved.channels):
        bits = by_id[f"ch{c.index}.tx.bits"]
        if c.kind == "dcs":
            current = by_id[f"ch{c.index}.{measured_stage(c)}"]
            dsp = c.rx.dsp
            if dsp is None:
                out[c.index] = measure_coherent(current.samples[0], bits.data[0],
                                                c.modulation.name, rc.samples_per_symbol,
                                                guard=rc.edge_guard_symbols)
            elif dsp.mode == "blind":
                out[c.index], symbols[c.index] = measure_blind(
                    current.samples, bits.data, c.modulation.name, guard=rc.edge_guard_symbols)
            else:
                out[c.index], symbols[c.index] = measure_data_aided(
                    current.samples[:c.pol.n_pol], bits.data, c.modulation.name,
                    rc.samples_per_symbol, guard=rc.edge_guard_symbols,
                    taps=dsp.equalizer_taps, phase_window=dsp.phase_window,
                    block_length=dsp.block_length)
            continue
        current = by_id[f"ch{c.index}.rx.photodiode"]
        if c.modulation.bits_per_symbol > 1:          # PAM4
            out[c.index] = measure_pam(current.samples[0].real, bits.data[0],
                                       c.modulation.bits_per_symbol, rc.samples_per_symbol,
                                       guard=rc.edge_guard_symbols)
            continue
        out[c.index] = measure_ook(current.samples[0].real, bits.data[0], rc.samples_per_symbol,
                                   guard=rc.edge_guard_symbols)
    return out, symbols

def run(system: SystemConfig, simulation: SimulationConfig,
        previous: Result | None = None) -> Result:
    """Roda o sistema."""
    violations = validate(system, simulation)
    if any(v.severity is Severity.ERROR for v in violations):
        raise ValidationFailed(violations)
    resolved = resolve(system, simulation)
    pipeline = build(system, simulation, resolved)
    ctx = SimContext(grid=resolved.grid, root_seed=simulation.root_seed)
    before = ({s.id: s for s in previous.stages}
              if previous is not None and previous.context == ctx else {})
    outputs: dict[str, Any] = {}
    recalculated: set[str] = set()
    stages: list[Stage] = []
    for sid, block, inputs in pipeline:
        old = before.get(sid)
        if old is not None and old.block == block and old.inputs == inputs \
                and not recalculated.intersection(inputs):
            out, dt, reused = old.output, 0.0, True
        else:
            if not inputs:
                x = None
            elif len(inputs) == 1:
                x = outputs[inputs[0]]
            else:
                x = [outputs[i] for i in inputs]
            t0 = time.perf_counter()
            out = block(x, ctx)
            dt, reused = time.perf_counter() - t0, False
            recalculated.add(sid)
        outputs[sid] = out
        stages.append(Stage(sid, block, out, dt, reused, inputs))
    metrics, symbols = _measure(system, resolved, stages)
    return Result(system, simulation, resolved, ctx, stages, metrics, violations, symbols)

def run_file(path: str, previous: Result | None = None) -> Result:
    """Carrega um cenario em YAML ou JSON e roda."""
    system, simulation = load(path)
    return run(system, simulation, previous)

_TOKEN = re.compile(r"^(\w+)(?:\[(\d+)\])?$")

def _replace_path(obj, tokens: list[str], value):
    if not tokens:
        return value
    m = _TOKEN.match(tokens[0])
    if m is None:
        raise ValueError(f"trecho de caminho invalido: {tokens[0]!r}")
    name, idx = m.group(1), m.group(2)
    if not hasattr(obj, name):
        raise ValueError(f"{type(obj).__name__} nao tem o campo {name!r}")
    child = getattr(obj, name)
    if idx is None:
        new = _replace_path(child, tokens[1:], value)
    else:
        items = list(child)
        items[int(idx)] = _replace_path(items[int(idx)], tokens[1:], value)
        new = tuple(items)
    return dataclasses.replace(obj, **{name: new})

def with_value(system: SystemConfig, simulation: SimulationConfig, parameter: str, value):
    """
    Caminhos relativos ao sistema ("link.spans[0].fiber.length", "channels[0].launch_power") ou,
    com o prefixo "simulation.", a simulacao ("simulation.root_seed").
    """
    tokens = parameter.split(".")
    if tokens[0] == "simulation":
        return system, _replace_path(simulation, tokens[1:], value)
    if tokens[0] == "system":
        tokens = tokens[1:]
    return _replace_path(system, tokens, value), simulation

@dataclass
class Sweep:
    parameter: str
    values: np.ndarray
    metrics: list[dict[int, Measurement]]
    received_power: list[dict[int, float]]          # W, na entrada do receptor
    results: list[Result] | None = None              # so com keep_results=True

    def metric(self, name: str, channel: int = 0) -> np.ndarray:
        """Uma metrica (campo de QMeasurement ou de CoherentMeasurement, por exemplo "q",
        "ber_q" ou "evm") ao longo da varredura."""
        return np.array([getattr(m[channel], name) for m in self.metrics])

    def to_dict(self) -> dict:
        return {"parameter": self.parameter, "values": self.values.tolist(),
                "metrics": [{str(ch): {**dataclasses.asdict(q),
                                       "received_power_dbm": w_to_dbm(p[ch])}
                             for ch, q in m.items()}
                            for m, p in zip(self.metrics, self.received_power)]}

def _point(system: SystemConfig, simulation: SimulationConfig, parameter: str, value: float,
           whole: bool):
    """Um ponto da varredura num processo à parte. Devolve o resultado inteiro só se pedido,
    porque ele leva os sinais de todos os estágios de volta ao processo principal."""
    s, sim = with_value(system, simulation, parameter, value)
    r = run(s, sim)
    return r.metrics, {ch: r.received_power(ch) for ch in r.metrics}, (r if whole else None)

def sweep(system: SystemConfig, simulation: SimulationConfig, parameter: str, values,
          keep_results: bool = False,
          on_point: Callable[[int, float, Result], None] | None = None,
          processes: int | None = 1) -> Sweep:
    """
    Roda o sistema para cada valor de `parameter`.

    processes: quantos pontos rodam ao mesmo tempo, cada um num processo. Com 1 (padrão), os
    pontos rodam em sequência e os estágios que não mudam de um ponto para o outro são
    reaproveitados. Com mais, cada ponto roda inteiro no seu processo; None usa um processo por
    núcleo. As métricas são as mesmas nos dois casos, porque o ruído de cada bloco sai da
    semente, não da ordem. Cada processo guarda uma simulação inteira na memória. No Windows, um
    script que chama a varredura em paralelo precisa do `if __name__ == "__main__":`.
    """
    values = np.asarray(values, dtype=float)
    if processes is None:
        processes = os.cpu_count() or 1
    processes = max(1, min(int(processes), len(values)))
    metrics, powers, results = [], [], []
    if processes == 1:
        previous = None
        for i, v in enumerate(values):
            s, sim = with_value(system, simulation, parameter, float(v))
            r = run(s, sim, previous)
            metrics.append(r.metrics)
            powers.append({ch: r.received_power(ch) for ch in r.metrics})
            if keep_results:
                results.append(r)
            if on_point is not None:
                on_point(i, float(v), r)
            previous = r
        return Sweep(parameter, values, metrics, powers, results if keep_results else None)
    whole = keep_results or on_point is not None
    with ProcessPoolExecutor(max_workers=processes) as pool:
        futures = [pool.submit(_point, system, simulation, parameter, float(v), whole)
                   for v in values]
        for i, (v, f) in enumerate(zip(values, futures)):
            m, p, r = f.result()
            metrics.append(m)
            powers.append(p)
            if keep_results:
                results.append(r)
            if on_point is not None:
                on_point(i, float(v), r)
    return Sweep(parameter, values, metrics, powers, results if keep_results else None)
