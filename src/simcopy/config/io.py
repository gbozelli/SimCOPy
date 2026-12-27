"""Carregamento de configuração via YAML ou JSON."""
from __future__ import annotations
import json
from typing import Any
import yaml
from ..core.units import C_LIGHT, dbm_to_w, pmd_ps_sqrt_km_to_si
from .channel import (CoherentChannel, IMDDChannel, CoherentTransmitter, CoherentReceiver,
                      IMDDTransmitter, IMDDReceiver, DirectModulation, ExternalModulation, Pol,
                      DCS_FORMATS, IMDD_FORMATS)
from .components import (DSPConfig, CWLaserConfig, MZMConfig, IQMZMConfig, IQImpairments,
                         PhotodiodeConfig, ADCConfig, RateEquationLaserConfig,
                         ElectricalFilterConfig, OpticalFilterConfig, PolarizationBeamConfig)
from .link import (LinkConfig, SpanConfig, FiberConfig, BirefringenceConfig, AmplifierConfig,
                   MuxConfig)
from .system import SystemConfig, ConfigError
from .simulation import SimulationConfig

_INT_KEYS = {"index", "seed", "s21_order", "filter_order", "samples_per_symbol",
             "resolution_bits", "n_symbols", "root_seed", "equalizer_taps", "phase_window",
             "block_length", "optical_filter_order", "cma_iterations", "rde_iterations",
             "dd_iterations", "test_angles"}

def _num(x: Any, key=None) -> float:
    # str -> float ou int, caso haja um número no yaml/json
    if isinstance(x, dict):
        return {k: _num(v, k) for k, v in x.items()}
    if isinstance(x, list):
        return [_num(v, key) for v in x]
    if isinstance(x, str):
        try:
            x = float(x)
        except ValueError:
            return x
    if key in _INT_KEYS and isinstance(x, float):
        return int(x)
    return x

def _only(d: dict, allowed: set, where: str) -> dict:
    """Recusa chave desconhecida em vez de descartá-la"""
    extra = sorted(set(d) - allowed)
    if extra:
        raise ConfigError(f"{where}: chave(s) desconhecida(s) {extra}.\n"
                          f"  Chaves aceitas: {sorted(allowed)}.")
    return d

def _pick(d: dict, keys) -> dict:
    """Só as chaves de `keys` que estão no arquivo. O que falta fica com o padrão da classe, que
    é o único lugar onde ele está escrito."""
    return {k: d[k] for k in keys if k in d}

def _required(d: dict, key: str, where: str):
    if key not in d:
        raise ConfigError(f"{where}: falta '{key}' (campo obrigatorio, sem valor padrao).")
    return d[key]

def _power(d: dict, key: str):
    """Potencia em W (`key`) ou em dBm (`key_dbm`); nunca as duas."""
    if key in d and f"{key}_dbm" in d:
        raise ConfigError(f"Informe '{key}' (W) ou '{key}_dbm', nao os dois.")
    if f"{key}_dbm" in d:
        return dbm_to_w(d[f"{key}_dbm"])
    return d.get(key)

# cada função converte um bloco do YAML na sua classe, com suas respectivas checagens

def _rate_laser(d: dict, where: str) -> RateEquationLaserConfig:
    try:
        return RateEquationLaserConfig(**d)
    except TypeError as e:
        raise ConfigError(f"{where}: {e}") from None

def _laser(d):
    # `power` em W ou em dbm, nunca os dois
    d = dict(d or {})
    if "power_dbm" in d:
        if "power" in d:
            raise ConfigError("laser: informe 'power' (W) ou 'power_dbm', nao os dois.")
        d["power"] = dbm_to_w(d.pop("power_dbm"))
    return CWLaserConfig(**d)

def _mzm(d):
    return MZMConfig(**(d or {}))

def _iq_mzm(d, where: str) -> IQMZMConfig:
    d = d or {}
    bias = sorted({"vpi", "vbias"} & set(d))
    if bias:
        two = len(bias) == 2
        raise ConfigError(f"{where}: {' e '.join(repr(k) for k in bias)} "
                          f"{'não se aplicam' if two else 'não se aplica'} ao coerente. Causa: "
                          f"cada MZM do modulador IQ trabalha sempre no nulo, e o acionamento é "
                          f"tx.drive_depth. {'Tire as duas chaves' if two else 'Tire a chave'}.")
    _only(d, {"insertion_loss_db", "extinction_ratio_db", "s21_bandwidth", "s21_order"}, where)
    return IQMZMConfig(**d)

def _pd(d):
    return PhotodiodeConfig(**(d or {}))

def _adc(d):
    return ADCConfig(**(d or {}))

def _driver(d):
    return ElectricalFilterConfig(**d) if d else None

def _optical_filter(d, where: str):
    if not d:
        return None
    _only(d, {"bandwidth", "filter_type", "filter_order"}, where)
    return OpticalFilterConfig(**d)

def _amp(d: dict, where: str) -> AmplifierConfig:
    _only(d, {"mode", "gain_db", "output_power", "output_power_dbm", "noise_figure_db",
              "saturation_power", "saturation_power_dbm"}, where)
    kw = _pick(d, ("mode", "gain_db", "noise_figure_db"))
    for key in ("output_power", "saturation_power"):
        if _power(d, key) is not None:
            kw[key] = _power(d, key)
    try:
        return AmplifierConfig(**kw)
    except ConfigError as e:
        raise ConfigError(f"{where}: {e}") from None

def _frontend(fe: dict, where: str):
    """Variante do transmissor IMDD. O padrão é o IMDDTransmitter (mod. externa)."""
    scheme = fe.get("scheme", "external")
    if scheme == "external":
        _only(fe, {"scheme", "laser", "mzm", "drive_amplitude"}, where)
        return ExternalModulation(laser=_laser(fe.get("laser")), mzm=_mzm(fe.get("mzm")),
                                  **_pick(fe, ("drive_amplitude",)))
    if scheme == "direct":
        _only(fe, {"scheme", "laser", "bias_ratio", "modulation_ratio"}, where)
        return DirectModulation(
            laser=_rate_laser(_required(fe, "laser", where), f"{where}.laser"),
            bias_ratio=_required(fe, "bias_ratio", where),
            modulation_ratio=_required(fe, "modulation_ratio", where))
    raise ConfigError(f"{where}: scheme = {scheme!r}; use 'direct' ou 'external'.")


def _dsp(d, where: str) -> DSPConfig:
    """`dsp: {}` liga o DSP com os padroes de DSPConfig."""
    d = d or {}
    _only(d, {"cd_compensation", "frequency_offset", "matched_filter", "equalizer_taps",
              "phase_window", "block_length", "mode", "step_size", "cma_iterations",
              "rde_iterations", "dd_iterations", "test_angles", "stokes_demux"}, where)
    return DSPConfig(**d)

def _mux(d) -> MuxConfig:
    if not d:
        return MuxConfig()
    _only(d, {"insertion_loss_db", "optical_filter"}, "system.mux")
    return MuxConfig(optical_filter=_optical_filter(d.get("optical_filter"),
                                                    "system.mux.optical_filter"),
                     **_pick(d, ("insertion_loss_db",)))

_COHERENT_TX = ("rolloff", "drive_depth", "predistortion", "pulse")
_COHERENT_RX = ("lo_source", "lo_frequency_offset", "optical_bandwidth", "optical_filter_order")

def _coherent(channel: dict) -> CoherentChannel:
    tx, rx = channel.get("tx") or {}, channel.get("rx") or {}
    where = f"canal {channel.get('index')}"
    _only(tx, {"laser", "mzm", "iq", "pbc", *_COHERENT_TX}, f"{where}: tx")
    _only(rx, {"lo", "dsp", "photodiode", "adc", "pbs", *_COHERENT_RX}, f"{where}: rx")
    pol = {"pol": Pol[channel["pol"]]} if "pol" in channel else {}
    return CoherentChannel(
        index=channel["index"], symbol_rate=channel["symbol_rate"], seed=channel["seed"],
        modulation=DCS_FORMATS[channel["modulation"]], launch_power=_power(channel, "launch_power"),
        **pol,

        tx=CoherentTransmitter(laser=_laser(tx.get("laser")),
                               mzm=_iq_mzm(tx.get("mzm"), f"{where}: tx.mzm"),
                               iq=IQImpairments(**(tx.get("iq") or {})),
                               pbc=PolarizationBeamConfig(**(tx.get("pbc") or {})),
                               **_pick(tx, _COHERENT_TX)),

        rx=CoherentReceiver(lo=_laser(rx.get("lo")),
                            dsp=_dsp(rx["dsp"], f"{where}: rx.dsp") if "dsp" in rx else None,
                            photodiode=_pd(rx.get("photodiode")), adc=_adc(rx.get("adc")),
                            pbs=PolarizationBeamConfig(**(rx.get("pbs") or {})),
                            **_pick(rx, _COHERENT_RX)))

def _imdd(channel: dict) -> IMDDChannel:
    tx, rx = channel.get("tx") or {}, channel.get("rx") or {}
    where = f"canal {channel.get('index')}: tx"
    _only(tx, {"frontend", "driver", "rolloff"}, where)
    fe = tx.get("frontend") or {}
    frontend = _frontend(fe, f"{where}.frontend")
    if "pol" in channel and channel["pol"] != "SP":
        raise ConfigError(f"Canal {channel['index']}: 'pol' nao se aplica.\n"
                          f"  Causa: channel.kind = IMDD, que e sempre SP.")
    _only(rx, {"photodiode", "adc", "optical_filter"}, f"canal {channel.get('index')}: rx")
    return IMDDChannel(index=channel["index"], symbol_rate=channel["symbol_rate"],
                       seed=channel["seed"],
                       modulation=IMDD_FORMATS[channel["modulation"]],
                       launch_power=_power(channel, "launch_power"),
                       tx=IMDDTransmitter(frontend=frontend, driver=_driver(tx.get("driver")),
                                          **_pick(tx, ("rolloff",))),
                       rx=IMDDReceiver(photodiode=_pd(rx.get("photodiode")),
                                       adc=_adc(rx.get("adc")),
                                       optical_filter=_optical_filter(
                                           rx.get("optical_filter"),
                                           f"canal {channel.get('index')}: rx.optical_filter")))

def _center_frequency(s: dict) -> dict:
    """
    Aceita center_frequency e/ou center_wavelength.
    Aceita os dois só se ambos forem coerentes.
    Ambos precisam respeitar a relação c = lambda * f
    Sem nenhum dos dois, fica o padrão de SystemConfig.
    """
    f, lam = s.get("center_frequency"), s.get("center_wavelength")
    if f is None and lam is None:
        return {}
    if f is not None and lam is not None:
        if abs(C_LIGHT / f - lam) / lam > 1e-6:
            raise ConfigError(
                f"center_frequency = {f/1e12:.4f} THz e center_wavelength = "
                f"{lam*1e9:.3f} nm nao sao coerentes: c/f = {C_LIGHT/f*1e9:.3f} nm.\n"
                f"  Informe apenas um dos dois; o outro e derivado.")
        return {"center_frequency": f}
    return {"center_frequency": f if f is not None else C_LIGHT / lam}

def _read(path) -> dict:
    with open(path, encoding="utf-8") as fh:
        if str(path).lower().endswith(".json"):
            return json.load(fh)
        return yaml.safe_load(fh)

def load(path: str) -> tuple[SystemConfig, SimulationConfig]:
    raw = _num(_read(path))
    s, sim = raw["system"], raw["simulation"]

    # carregamento dos canais (tx, rx)
    chans = []
    for c in s["channels"]:
        if c["kind"] == "dcs":
            chans.append(_coherent(c))
        elif c["kind"] == "imdd":
            chans.append(_imdd(c))
        else:
            raise ConfigError(f"kind desconhecido: {c['kind']!r} (use 'imdd' ou 'dcs')")

    # carregamento dos spans do enlace 
    lk = s["link"]
    spans = []
    for k, sp in enumerate(lk["spans"]):
        where = f"link.spans[{k}]"
        _only(sp, {"fiber", "amplifier"}, where)
        f = dict(sp["fiber"])
        # configurações da fibra
        b = f.pop("birefringence", {}) or {}
        _only(b, {"pmd_coefficient_ps_sqrt_km", "correlation_length", "enabled"},
              f"{where}.fiber.birefringence")
        pmd = ({"pmd_coefficient": pmd_ps_sqrt_km_to_si(b["pmd_coefficient_ps_sqrt_km"])}
               if "pmd_coefficient_ps_sqrt_km" in b else {})
        bir = BirefringenceConfig(**pmd, **_pick(b, ("correlation_length", "enabled")))
        # amplificador
        amp = _amp(sp["amplifier"], f"{where}.amplifier") if sp.get("amplifier") else None
        spans.append(SpanConfig(fiber=FiberConfig(birefringence=bir, **f), amplifier=amp))
    b = lk.get("booster")
    booster = _amp(b, "link.booster") if b else None

    # carregamento do sistema
    system = SystemConfig(channels=tuple(chans),
                          link=LinkConfig(spans=tuple(spans), booster=booster),
                          mux=_mux(s.get("mux")), **_center_frequency(s),
                          **_pick(s, ("channel_spacing",)))
    
    # carregamento da simulação
    simulation = SimulationConfig.from_channels(
        symbol_rates=[c.symbol_rate for c in chans],
        samples_per_symbol=sim["samples_per_symbol"], n_symbols=sim["n_symbols"],
        **_pick(sim, ("root_seed", "force_power_of_two", "ssfm_max_step",
                      "ssfm_max_phase_change_deg", "ssfm_local_error", "broadening_margin",
                      "shot_noise", "thermal_noise", "mutual_information", "precision",
                      "device", "fft", "measured_channels", "threads")))
    return system, simulation
