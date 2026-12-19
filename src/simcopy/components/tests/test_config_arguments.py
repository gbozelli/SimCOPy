import inspect
import pytest
from simcopy.components.link.amplifier import Amplifier
from simcopy.components.link.fiber import Fiber
from simcopy.components.link.polarization import (PolarizationBeamCombiner,
                                                  PolarizationBeamSplitter)
from simcopy.components.measurement.aligner import TransmittedAligner
from simcopy.components.measurement.meters import (BlindMeter, CoherentMeter, InformationMeter,
                                                  OOKMeter, PAMMeter, SymbolMeter)
from simcopy.components.rx.adc import BlindReceiver
from simcopy.components.rx.coherent import CoherentFrontEnd
from simcopy.components.rx.data_aided import DataAidedReceiver
from simcopy.components.rx.demapper import Demapper
from simcopy.components.rx.photodiode import Photodiode
from simcopy.components.tx.iq_driver import NyquistDriver
from simcopy.components.tx.iq_modulator import IQModulator
from simcopy.components.tx.laser import CWLaser, DirectModulatedLaser
from simcopy.components.tx.mapper import Mapper
from simcopy.components.tx.modulator import ExternalModulator
from simcopy.kernels.link.fiber.ssfm import propagate
from simcopy.kernels.measurement.data_aided import data_aided_receiver
from simcopy.kernels.rx.dsp import (adaptive_equalizer, blind_phase_search, blind_receiver,
                                    carrier_recovery)
from simcopy.kernels.rx.photodiode import receiver_noise

FROM_CONFIG = [
    (Fiber, ("fiber", "frequency", "id", "max_step", "max_phase_deg", "local_error")),
    (Amplifier, ("amplifier", "frequency", "n_channels", "id")),
    (Photodiode, ("photodiode", "symbol_rate", "id")),
    (PolarizationBeamSplitter, ("pbs",)),
    (PolarizationBeamCombiner, ("pbc",)),
    (CoherentFrontEnd, ("photodiode", "symbol_rate", "id", "n_pol")),
    (CWLaser, ("laser", "frequency", "rng_role")),
    (DirectModulatedLaser, ("laser", "frequency", "bias_ratio", "modulation_ratio", "noise")),
    (IQModulator, ("mzm", "iq", "drive_depth", "predistortion")),
    (ExternalModulator, ("laser", "mzm", "frequency", "drive_amplitude")),
    (NyquistDriver, ("symbol_rate", "rolloff", "pulse")),
    (Mapper, ("modulation", "symbol_rate")),
    (Demapper, ("modulation",)),
    (DataAidedReceiver, ("samples_per_symbol", "guard", "dsp")),
    (TransmittedAligner, ("modulation", "guard")),
    (OOKMeter, ("samples_per_symbol", "guard")),
    (PAMMeter, ("bits_per_symbol", "samples_per_symbol", "guard")),
    (CoherentMeter, ("modulation", "samples_per_symbol", "guard")),
    (SymbolMeter, ("modulation", "samples_per_symbol", "guard")),
    (BlindMeter, ("modulation", "guard")),
    (InformationMeter, ("modulation", "samples_per_symbol", "guard")),
    (BlindReceiver, ("modulation", "dsp")),
    (propagate, ("p", "max_step", "max_phase_deg")),
    (receiver_noise, ("shot",)),
    (adaptive_equalizer, ("taps", "step", "cma_passes", "rde_passes")),
    (blind_phase_search, ("test_angles", "window")),
    (carrier_recovery, ("test_angles", "window")),
    (blind_receiver, ("taps", "step", "cma_passes", "rde_passes", "dd_iterations",
                      "test_angles", "window", "stokes")),
    (data_aided_receiver, ("taps", "phase_window", "block_length")),
]

NEUTRAL = [
    (CWLaser, "frequency_offset", 0.0),
    (CWLaser, "channel_offset", 0.0),
    (ExternalModulator, "channel_offset", 0.0),
    (receiver_noise, "thermal", 0.0),
    (propagate, "rng", None),
    (propagate, "local_error", None),
    (propagate, "precision", "double"),
    (Fiber, "precision", "double"),
    (propagate, "device", "cpu"),
    (Fiber, "device", "cpu"),
    (Amplifier, "signal_band", None),
]


@pytest.mark.parametrize("target, name",
                         [(t, n) for t, names in FROM_CONFIG for n in names],
                         ids=lambda x: getattr(x, "__name__", x))
def test_arguments_from_the_configuration_have_no_default(target, name):
    assert inspect.signature(target).parameters[name].default is inspect.Parameter.empty


@pytest.mark.parametrize("target, name, value", NEUTRAL, ids=lambda x: getattr(x, "__name__", x))
def test_remaining_defaults_are_neutral(target, name, value):
    assert inspect.signature(target).parameters[name].default == value
