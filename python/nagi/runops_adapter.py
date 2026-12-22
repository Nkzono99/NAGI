"""runops (>= 2.13) adapter for NAGI, published as the ``nagi`` entry point.

The module imports only the standard library; runops is imported inside the methods.

Run directory: ``input/nagi.toml`` is the case's ``nagi.toml`` with the run's parameters applied as
dotted keys (``run.dt``, ``species.0.maxwellian.0.density``); ``[output] directory`` is set to
``../work/output`` (nagi-sim resolves it against the input file). ``work/output/status.json`` says
``completed``, ``stopped`` (``run.walltime`` reached, checkpoint written) or ``running``.

``runo new --from RUN --continue`` points ``run.resume_from`` at the output of the source run, so the
checkpoint is read from there and nothing is copied: keep the source's ``work/output/checkpoint``
until the new run has written its own. ``run.steps`` and ``run.end_time`` count from the very start.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

INPUT = "input/nagi.toml"
OUTPUT = "work/output"
OUTPUT_FROM_INPUT = "../work/output"
_PACKAGE = Path(__file__).resolve().parent


class Adapter:
    """One ``nagi-sim`` run per run directory."""

    name = "nagi"

    # ---- required ----------------------------------------------------
    def render_inputs(self, params: dict[str, Any], run_dir: Path) -> list[str]:
        """Apply dotted-key ``params`` to ``input/nagi.toml`` and send the output to work/."""
        from runops.adapters import toml_override

        path = run_dir / INPUT
        if not path.is_file():
            raise ValueError("case must contain nagi.toml")
        fixed = {"output.directory": OUTPUT_FROM_INPUT}
        # steps and end_time exclude each other: a parameter for one replaces the other of the case.
        run = _load(path).get("run", {})
        for key, other in (("run.steps", "end_time"), ("run.end_time", "steps")):
            if key in params and other in run:
                _drop(path, other)
        toml_override(path, {**params, **fixed})
        return [INPUT]

    def build_command(self, runtime: Any, run_dir: Path) -> list[str]:
        """``nagi-sim input/nagi.toml``; runops puts the MPI launcher in front."""
        executable = str(runtime.executable)
        if Path(executable).name == "nagi":
            raise ValueError(
                "[simulators.nagi] executable is the Python command `nagi`; set resolver_mode = "
                '"local_executable" and executable = "/path/to/nagi-sim"'
            )
        return [executable if executable not in ("", ".") else "nagi-sim", INPUT]

    def detect_status(self, run_dir: Path) -> str:
        work = run_dir / "work"
        if not work.is_dir():
            return "unknown"
        if _status(run_dir).get("status") == "completed":
            return "completed"
        return "failed" if any(work.iterdir()) else "unknown"

    # ---- optional ----------------------------------------------------
    def case_template(self) -> dict[str, str]:
        return {"nagi.toml": (_PACKAGE / "templates" / "landau_1d1v.toml").read_text(encoding="utf-8")}

    def keep_patterns(self) -> list[str]:
        """Everything but the checkpoints and full distributions."""
        return [
            "output/*.json",
            "output/*.csv",
            "output/*.toml",
            "output/solid.npy",
            "output/fields/*",
            "output/phase/*",
            "stdout.*",
            "stderr.*",
            "*.out",
            "*.err",
        ]

    def progress(self, run_dir: Path) -> dict[str, Any] | None:
        s = _status(run_dir)
        if "step" not in s:
            return None
        return {"done": s["step"], "total": s["steps"], "unit": "step", "start": s.get("first_step", 0)}

    def extend_inputs(self, src_run: Path, run_dir: Path, params: dict[str, Any]) -> list[str]:
        """Resume from the newest checkpoint of ``src_run``."""
        from runops.adapters import toml_override

        source = (src_run / OUTPUT).resolve()
        if not any((source / "checkpoint" / slot / "state.txt").is_file() for slot in "ab"):
            raise ValueError(f"{source}/checkpoint has no complete checkpoint (output.checkpoint_every, run.walltime)")
        toml_override(run_dir / INPUT, {"run.resume_from": str(source)})
        return [INPUT]

    def continuation_keys(self) -> list[str]:
        return ["run.steps", "run.end_time", "run.walltime", "run.resume_from", "output.*"]

    def check_inputs(self, run_dir: Path) -> list[str]:
        """Rank counts that nagi-sim would refuse after the queue wait."""
        ranks = _load(run_dir / INPUT).get("grid", {}).get("ranks")
        job = _load(run_dir / "manifest.toml").get("job", {})
        started = job.get("ntasks") or job.get("processes")
        if not ranks or not isinstance(started, int):
            return []
        product = 1
        for n in ranks:
            product *= n
        if product == started:
            return []
        return [
            f"grid.ranks multiply to {product} but the job starts {started} MPI ranks"
        ]

    def agent_context_dir(self) -> Path | None:
        context = _PACKAGE / "agent_context"
        return context if (context / "skills").is_dir() else None


def _load(path: Path) -> dict[str, Any]:
    import tomllib

    try:
        return tomllib.loads(path.read_text(encoding="utf-8"))
    except (OSError, tomllib.TOMLDecodeError):
        return {}


def _drop(path: Path, key: str) -> None:
    """Remove ``key`` of [run] from the file."""
    lines, inside = [], False
    for line in path.read_text(encoding="utf-8").splitlines(keepends=True):
        text = line.strip()
        if text.startswith("["):
            inside = text.split("#")[0].strip() == "[run]"
        if inside and text.split("=")[0].strip() == key:
            continue
        lines.append(line)
    path.write_text("".join(lines), encoding="utf-8")


def _status(run_dir: Path) -> dict[str, Any]:
    try:
        return json.loads((run_dir / OUTPUT / "status.json").read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}
