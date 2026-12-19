import dataclasses
import typing
import pytest
from simcopy.config.channel import Modulation
from simcopy.config.levels import KEY, Level, advanced, basic, development, fields_up_to, level
from simcopy.config.simulation import SimulationConfig
from simcopy.config.system import (AmplifierConfig, CoherentChannel, CoherentReceiver,
                                   CoherentTransmitter, CWLaserConfig, DSPConfig, FiberConfig,
                                   IMDDChannel, IMDDTransmitter, IQImpairments, MZMConfig,
                                   PhotodiodeConfig, SystemConfig)


def reachable(root):
    seen, todo = [], [root]
    while todo:
        cls = todo.pop()
        if cls in seen or cls is Modulation:
            continue
        seen.append(cls)
        for hint in typing.get_type_hints(cls).values():
            stack = [hint]
            while stack:
                t = stack.pop()
                stack.extend(typing.get_args(t))
                if dataclasses.is_dataclass(t):
                    todo.append(t)
    return seen


CLASSES = reachable(SystemConfig) + [SimulationConfig]
FIELDS = [(c, f.name) for c in CLASSES for f in dataclasses.fields(c)]

BASIC = [(CoherentChannel, "launch_power"), (IMDDChannel, "launch_power"),
         (CoherentChannel, "symbol_rate"), (IMDDChannel, "symbol_rate"),
         (CoherentChannel, "modulation"), (IMDDChannel, "modulation"),
         (FiberConfig, "length"), (AmplifierConfig, "gain_db"),
         (AmplifierConfig, "output_power"), (AmplifierConfig, "noise_figure_db")]
ADVANCED = [(CoherentTransmitter, "rolloff"), (IMDDTransmitter, "rolloff"),
            (PhotodiodeConfig, "bandwidth_factor"), (PhotodiodeConfig, "filter_order"),
            (MZMConfig, "s21_bandwidth"), (IQImpairments, "phase_imbalance_deg"),
            (IQImpairments, "skew"), (CoherentReceiver, "lo"),
            (CoherentReceiver, "lo_frequency_offset"), (DSPConfig, "cma_iterations"),
            (DSPConfig, "dd_iterations"), (IMDDTransmitter, "driver")]
DEVELOPMENT = [(DSPConfig, "mode"), (CoherentTransmitter, "predistortion"),
               (DSPConfig, "stokes_demux"), (SimulationConfig, "force_power_of_two"),
               (SimulationConfig, "ssfm_max_step"), (SimulationConfig, "ssfm_max_phase_change_deg"),
               (SimulationConfig, "ssfm_local_error")]


def test_every_configuration_class_is_reached():
    assert {SystemConfig, CoherentChannel, IMDDChannel, DSPConfig, CWLaserConfig,
            FiberConfig, AmplifierConfig} <= set(CLASSES)


@pytest.mark.parametrize("cls, name", FIELDS, ids=lambda x: getattr(x, "__name__", x))
def test_every_field_has_a_level(cls, name):
    assert isinstance(level(cls, name), Level)


@pytest.mark.parametrize("expected, cls, name",
                         [(Level.BASIC, c, n) for c, n in BASIC]
                         + [(Level.ADVANCED, c, n) for c, n in ADVANCED]
                         + [(Level.DEVELOPMENT, c, n) for c, n in DEVELOPMENT],
                         ids=lambda x: getattr(x, "__name__", x))
def test_levels_follow_the_proposal(expected, cls, name):
    assert level(cls, name) is expected


@pytest.mark.parametrize("cls", [CWLaserConfig, DSPConfig, SimulationConfig, FiberConfig])
@pytest.mark.parametrize("as_instance", [False, True])
def test_level_reads_classes_and_instances(cls, as_instance):
    target = cls(**{f.name: 1.0 for f in dataclasses.fields(cls)
                    if f.default is dataclasses.MISSING
                    and f.default_factory is dataclasses.MISSING}) if as_instance else cls
    assert [level(target, f.name) for f in dataclasses.fields(cls)] == \
        [f.metadata[KEY] for f in dataclasses.fields(cls)]


@pytest.mark.parametrize("cls", [CWLaserConfig, SystemConfig, SimulationConfig])
@pytest.mark.parametrize("name", ["power_dbm", "nivel", ""])
def test_unknown_field_is_refused(cls, name):
    with pytest.raises(KeyError, match="não tem o campo"):
        level(cls, name)


@pytest.mark.parametrize("cls", CLASSES, ids=lambda x: x.__name__)
def test_each_level_shows_the_previous_ones(cls):
    shown = [set(fields_up_to(cls, top)) for top in Level]
    assert shown[0] <= shown[1] <= shown[2]
    assert shown[2] == {f.name for f in dataclasses.fields(cls)}


@pytest.mark.parametrize("cls", CLASSES, ids=lambda x: x.__name__)
@pytest.mark.parametrize("top", list(Level))
def test_shown_fields_keep_the_class_order(cls, top):
    names = [f.name for f in dataclasses.fields(cls)]
    shown = fields_up_to(cls, top)
    assert list(shown) == [n for n in names if n in shown]


@pytest.mark.parametrize("helper, expected", [(basic, Level.BASIC), (advanced, Level.ADVANCED),
                                              (development, Level.DEVELOPMENT)])
@pytest.mark.parametrize("default", [0.0, None, "x"])
def test_helpers_keep_the_default(helper, expected, default):
    f = helper(default)
    assert (f.default, f.metadata[KEY]) == (default, expected)


@pytest.mark.parametrize("helper", [basic, advanced, development])
@pytest.mark.parametrize("factory", [list, dict, DSPConfig])
def test_helpers_keep_the_factory(helper, factory):
    f = helper(factory=factory)
    assert f.default_factory is factory
    assert f.default is dataclasses.MISSING


@pytest.mark.parametrize("helper", [basic, advanced, development])
def test_helpers_without_default_leave_the_field_required(helper):
    f = helper()
    assert f.default is dataclasses.MISSING
    assert f.default_factory is dataclasses.MISSING

