import json
from pathlib import Path
import pytest
import yaml

from simcopy.cli import main

EXAMPLES = Path(__file__).resolve().parents[3] / "examples"


def scenario(tmp_path, name, n_symbols):
    data = yaml.safe_load((EXAMPLES / name).read_text(encoding="utf-8"))
    data["simulation"]["n_symbols"] = n_symbols
    path = tmp_path / name
    path.write_text(yaml.safe_dump(data), encoding="utf-8")
    return path


@pytest.mark.parametrize("command", ["validate", "resolve"])
@pytest.mark.parametrize("name", ["imdd_ook_mzm.yaml", "coerente_qpsk.yaml"])
def test_validate_and_resolve_exit_zero(tmp_path, capsys, command, name):
    assert main([command, str(scenario(tmp_path, name, 512))]) == 0
    assert "grade   : fs =" in capsys.readouterr().out


@pytest.mark.parametrize("command", ["validate", "run"])
@pytest.mark.parametrize("n_symbols", [8, 16])
def test_validation_error_exits_one(tmp_path, capsys, command, n_symbols):
    path = scenario(tmp_path, "imdd_ook_mzm.yaml", n_symbols)
    assert main([command, str(path), "-o", str(tmp_path / "out")]) == 1
    assert "EdgeGuardFitsWindow" in capsys.readouterr().out
    assert not (tmp_path / "out").exists()


@pytest.mark.xfail(strict=True,
                   reason="guarda do coerente sem validação: quebra no receptor")
@pytest.mark.parametrize("command", ["validate", "run"])
@pytest.mark.parametrize("n_symbols", [32, 64])
def test_coherent_window_shorter_than_the_guards_exits_one(tmp_path, command, n_symbols):
    path = scenario(tmp_path, "coerente_dp16qam.yaml", n_symbols)
    assert main([command, str(path)]) == 1


@pytest.mark.parametrize("name", ["imdd_ook_mzm.yaml", "imdd_pam4_mzm.yaml", "coerente_qpsk.yaml",
                                  "coerente_dp16qam.yaml"])
@pytest.mark.parametrize("n_symbols", [512, 1024])
def test_run_prints_stages_and_summary(tmp_path, capsys, name, n_symbols):
    assert main(["run", str(scenario(tmp_path, name, n_symbols))]) == 0
    out = capsys.readouterr().out
    assert "ch0.measure" in out
    assert "canal 0:" in out


@pytest.mark.slow
@pytest.mark.parametrize("name, figure", [
    ("imdd_ook_mzm.yaml", "olho_ch0.pdf"),
    ("imdd_pam4_mzm.yaml", "olho_ch0.pdf"),
    ("coerente_qpsk.yaml", "constelacao_ch0.pdf"),
    ("coerente_dp16qam.yaml", "constelacao_ch0.pdf"),
])
@pytest.mark.parametrize("n_symbols", [512, 1024])
def test_run_writes_metrics_and_figures(tmp_path, capsys, name, figure, n_symbols):
    out = tmp_path / "out"
    assert main(["run", str(scenario(tmp_path, name, n_symbols)), "-o", str(out)]) == 0
    data = json.loads((out / "metricas.json").read_text(encoding="utf-8"))
    assert list(data["metrics"]) == ["0"]
    assert data["metrics"]["0"]["n_bits"] > 0
    assert data["stages"][-1]["id"] == "ch0.measure"
    assert {s["id"] for s in data["stages"]} <= set(capsys.readouterr().out.split())
    assert (out / "cadeia_ch0.pdf").stat().st_size > 0
    assert (out / figure).stat().st_size > 0
    assert any(out.glob("estagio_*.pdf"))


@pytest.mark.parametrize("processes", ["1", "2"])
@pytest.mark.parametrize("lengths", [("10e3", "20e3", "10e3"), ("5e3", "15e3", "5e3")])
def test_sweep_writes_the_curve(tmp_path, capsys, processes, lengths):
    out = tmp_path / "out"
    path = scenario(tmp_path, "imdd_ook_mzm.yaml", 512)
    code = main(["sweep", str(path), "--param", "link.spans[0].fiber.length", "--range",
                 *lengths, "--processes", processes, "-o", str(out)])
    assert code == 0
    data = json.loads((out / "varredura.json").read_text(encoding="utf-8"))
    start, stop, step = (float(v) for v in lengths)
    assert data["values"] == pytest.approx(list(range(int(start), int(stop) + 1, int(step))))
    assert len(data["metrics"]) == len(data["values"])
    assert (out / "varredura.pdf").stat().st_size > 0
    assert capsys.readouterr().out.count("link.spans[0].fiber.length = ") == len(data["values"])


@pytest.mark.parametrize("missing", [["--param", "link.spans[0].fiber.length"],
                                     ["--range", "1", "2", "1"]])
@pytest.mark.parametrize("name", ["imdd_ook_mzm.yaml", "coerente_qpsk.yaml"])
def test_sweep_needs_param_and_range(tmp_path, missing, name):
    with pytest.raises(SystemExit) as e:
        main(["sweep", str(scenario(tmp_path, name, 512)), *missing])
    assert e.value.code == 2
