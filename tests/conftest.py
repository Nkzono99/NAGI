"""Run nagi-sim on small problems.

NAGI_SIM names the executable (default: the newest build/*/app/nagi-sim). Tests marked ``mpi`` start
several ranks with NAGI_MPIRUN, e.g. "srun -n {n}" or "mpiexec -n {n}", and are skipped without it.
"""

import os
import shlex
import subprocess
from pathlib import Path

import pytest
from nagi import Run

ROOT = Path(__file__).resolve().parents[1]


def executable() -> str:
    if os.environ.get("NAGI_SIM"):
        return os.environ["NAGI_SIM"]
    builds = sorted(ROOT.glob("build/*/app/nagi-sim"), key=lambda p: p.stat().st_mtime)
    if not builds:
        pytest.exit("build nagi-sim first (scripts/build.sh), or set NAGI_SIM", 2)
    return str(builds[-1])


def toml(value) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, str):
        return f'"{value}"'
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(toml(v) for v in value) + "]"
    if isinstance(value, dict):
        return "{ " + ", ".join(f"{k} = {toml(v)}" for k, v in value.items()) + " }"
    return repr(value.item() if hasattr(value, "item") else value)


def dump(config: dict) -> str:
    """Lists of tables become inline tables, which nagi-sim reads the same way."""
    lines = []
    for section, body in config.items():
        if isinstance(body, list):
            lines.append(f"{section} = [\n" + "".join(f"  {toml(t)},\n" for t in body) + "]")
    for section, body in config.items():
        if isinstance(body, dict):
            lines.append(f"[{section}]")
            lines += [f"{k} = {toml(v)}" for k, v in body.items()]
    return "\n".join(lines) + "\n"


@pytest.fixture
def simulate(tmp_path):
    count = 0

    def go(config, *, ranks=1, threads=2, args=(), where=None, ok=True):
        nonlocal count
        count += 1
        directory = where or tmp_path / f"run{count}"
        directory.mkdir(exist_ok=True)
        (directory / "input.toml").write_text(dump(config))
        env = dict(os.environ, OMP_NUM_THREADS=str(threads))
        launcher = os.environ.get("NAGI_MPIRUN")
        command = []
        if ranks > 1:
            if not launcher:
                pytest.skip("NAGI_MPIRUN is not set")
        if launcher:
            command = shlex.split(launcher.format(n=ranks))
        else:
            env.pop("I_MPI_PMI_LIBRARY", None)  # a lone rank outside a Slurm step
        done = subprocess.run(
            [*command, executable(), "input.toml", *args],
            cwd=directory,
            env=env,
            capture_output=True,
            text=True,
            timeout=600,
        )
        if not ok:
            assert done.returncode != 0
            return done.stderr
        assert done.returncode == 0, done.stdout + done.stderr
        return Run(directory)

    return go


def pytest_configure(config):
    config.addinivalue_line("markers", "mpi: starts several MPI ranks")
