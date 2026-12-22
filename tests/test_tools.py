"""The Python side: command line, templates and the runops adapter."""

import sys
import tomllib
import types
from pathlib import Path
from types import SimpleNamespace

import pytest
from nagi.cli import main
from nagi.runops_adapter import Adapter

TEMPLATES = Path(__file__).resolve().parents[1] / "python/nagi/templates"


@pytest.mark.parametrize("name", ["landau_1d1v", "sheath_1d1v", "probe_2d2v"])
def test_templates_are_accepted(simulate, name):
    config = tomllib.loads((TEMPLATES / f"{name}.toml").read_text())
    simulate(config, args=["--check"], reads=False)


def test_info_and_plot(simulate, capsys):
    config = tomllib.loads((TEMPLATES / "landau_1d1v.toml").read_text())
    config["run"].pop("end_time", None)
    config["run"]["steps"] = 20
    r = simulate(config)
    main(["info", str(r.path)])
    assert "completed at step 20 of 20" in capsys.readouterr().out
    main(["plot", str(r.path)])
    assert list(r.path.glob("figures/*.png"))


@pytest.fixture
def run_dir(tmp_path, monkeypatch):
    """A run directory, with the one function of runops that the adapter calls."""

    def toml_override(path, params):
        from conftest import dump

        config = tomllib.loads(path.read_text())
        for key, value in params.items():
            *tables, last = key.split(".")
            node = config
            for part in tables:
                node = node[int(part)] if isinstance(node, list) else node.setdefault(part, {})
            node[last] = value
        path.write_text(dump(config))
        return config

    module = types.ModuleType("runops.adapters")
    module.toml_override = toml_override
    monkeypatch.setitem(sys.modules, "runops", types.ModuleType("runops"))
    monkeypatch.setitem(sys.modules, "runops.adapters", module)
    (tmp_path / "input").mkdir()
    (tmp_path / "input/nagi.toml").write_text(Adapter().case_template()["nagi.toml"])
    return tmp_path


def test_adapter_renders_and_judges(run_dir):
    adapter = Adapter()
    adapter.render_inputs({"run.steps": 5, "species.0.maxwellian.0.density": 2.0}, run_dir)
    config = tomllib.loads((run_dir / "input/nagi.toml").read_text())
    assert config["run"]["steps"] == 5 and "end_time" not in config["run"]
    assert config["species"][0]["maxwellian"][0]["density"] == 2.0
    assert config["output"]["directory"] == "../work/output"

    assert adapter.build_command(SimpleNamespace(executable="/x/nagi-sim"), run_dir) == [
        "/x/nagi-sim",
        "input/nagi.toml",
    ]
    with pytest.raises(ValueError, match="nagi-sim"):
        adapter.build_command(SimpleNamespace(executable="/x/bin/nagi"), run_dir)

    assert adapter.detect_status(run_dir) == "unknown"
    out = run_dir / "work/output"
    out.mkdir(parents=True)
    for state, verdict in (("running", "failed"), ("stopped", "failed"), ("completed", "completed")):
        (out / "status.json").write_text(f'{{"status": "{state}", "first_step": 0, "step": 3, "steps": 5}}')
        assert adapter.detect_status(run_dir) == verdict
    assert adapter.progress(run_dir) == dict(done=3, total=5, unit="step", start=0)


def test_adapter_continues(run_dir, tmp_path):
    adapter = Adapter()
    source = tmp_path / "source"
    with pytest.raises(ValueError, match="checkpoint"):
        adapter.extend_inputs(source, run_dir, {})
    slot = source / "work/output/checkpoint/b"
    slot.mkdir(parents=True)
    (slot / "state.txt").write_text("")
    adapter.extend_inputs(source, run_dir, {})
    config = tomllib.loads((run_dir / "input/nagi.toml").read_text())
    assert config["run"]["resume_from"] == str(source / "work/output")


def test_adapter_checks_the_ranks(run_dir):
    adapter = Adapter()
    adapter.render_inputs({"grid.ranks": [4]}, run_dir)
    (run_dir / "manifest.toml").write_text("[job]\nprocesses = 2\n")
    assert "4" in adapter.check_inputs(run_dir)[0]
    adapter.render_inputs({"grid.ranks": [2]}, run_dir)
    assert adapter.check_inputs(run_dir) == []
