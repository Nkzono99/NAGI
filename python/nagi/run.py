"""The output directory of one run.

Everything is read when asked for. Growing arrays are memory maps, so a run that is still
going can be opened; open it again to see new records.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class Surface:
    """A body or a domain face over time: mean potential, charge, and particles by species."""

    name: str
    time: np.ndarray
    potential: np.ndarray
    charge: np.ndarray
    absorbed: dict[str, np.ndarray]
    emitted: dict[str, np.ndarray]


@dataclass(frozen=True)
class Species:
    name: str
    charge: float
    mass: float
    cells: tuple[int, ...]
    lower: tuple[float, ...]
    upper: tuple[float, ...]

    def v(self, axis: int = 1) -> np.ndarray:
        """Cell centres of the velocity grid along ``axis`` (1, 2 or 3)."""
        i = axis - 1
        n = self.cells[i]
        return self.lower[i] + (np.arange(n) + 0.5) * (self.upper[i] - self.lower[i]) / n


class Run:
    """Output of ``nagi-sim``. ``path`` is the output directory, or a directory holding ``output/``."""

    def __init__(self, path: str | Path):
        path = Path(path)
        if not (path / "run.json").is_file():
            inside = [p for p in (path / "output", path / "work" / "output") if (p / "run.json").is_file()]
            if not inside:
                raise FileNotFoundError(f"no run.json in {path}")
            path = inside[0]
        self.path = path
        self.meta = json.loads((path / "run.json").read_text(encoding="utf-8"))
        self.species = {
            s["name"]: Species(
                s["name"], s["charge"], s["mass"], tuple(s["cells"]), tuple(s["lower"]), tuple(s["upper"])
            )
            for s in self.meta["species"]
        }

    def __repr__(self) -> str:
        return f"Run({str(self.path)!r}, {self.status['status']} at step {self.status['step']})"

    @property
    def status(self) -> dict:
        return json.loads((self.path / "status.json").read_text(encoding="utf-8"))

    @property
    def cells(self) -> tuple[int, ...]:
        return tuple(self.meta["cells"])

    def x(self, axis: int = 1) -> np.ndarray:
        """Cell centres along ``axis`` (1, 2 or 3)."""
        i = axis - 1
        lo, hi, n = self.meta["lower"][i], self.meta["upper"][i], self.cells[i]
        return lo + (np.arange(n) + 0.5) * (hi - lo) / n

    @cached_property
    def solid(self) -> np.ndarray:
        """0 in the plasma, b in the b-th body; indexed [x1, x2, ...]."""
        return np.load(self.path / "solid.npy").reshape(self.cells, order="F")

    # ---- tables ----------------------------------------------------

    def _table(self, name: str) -> np.ndarray:
        return np.atleast_1d(np.genfromtxt(self.path / name, delimiter=",", names=True, dtype=None, encoding="utf-8"))

    @cached_property
    def history(self) -> dict[str, np.ndarray]:
        """Columns of history.csv, and ``total_energy``."""
        table = self._table("history.csv")
        out = {k: table[k] for k in table.dtype.names}
        out["total_energy"] = out["field_energy"] + out["kinetic_energy"]
        return out

    @cached_property
    def surfaces(self) -> dict[str, Surface]:
        state, flux = self._table("surfaces.csv"), self._table("fluxes.csv")
        out = {}
        if state.size == 0:
            return out
        for name in dict.fromkeys(state["surface"].tolist()):
            row = state[state["surface"] == name]
            mine = flux[flux["surface"] == name]
            by = {s: mine[mine["species"] == s] for s in self.species}
            out[name] = Surface(
                name,
                row["time"],
                row["potential"],
                row["charge"],
                {s: t["absorbed"] for s, t in by.items()},
                {s: t["emitted"] for s, t in by.items()},
            )
        return out

    # ---- arrays ----------------------------------------------------

    @cached_property
    def field_times(self) -> np.ndarray:
        return np.atleast_1d(self._table("fields/steps.csv")["time"])

    def field(self, name: str) -> np.ndarray:
        """``name`` at every output time, indexed [time, x1, x2, ...].

        Names: ``phi``, ``rho``, ``e1``.., and by species ``n_<s>`` (density), ``g1_<s>``..
        (flux) and ``w1_<s>``.. (density times mean square velocity).
        """
        path = self.path / "fields" / f"{name}.npy"
        if not path.is_file():
            raise KeyError(f"no field {name!r}; this run has {', '.join(self.meta['fields'])}")
        return np.moveaxis(np.load(path, mmap_mode="r"), -1, 0)

    def temperature(self, species: str, axis: int = 1) -> np.ndarray:
        """m <(v - u)^2> along ``axis`` in units of the input temperature, [time, x1, ...]."""
        s = self.species[species]
        n = np.asarray(self.field(f"n_{species}"), float)
        with np.errstate(divide="ignore", invalid="ignore"):
            u = self.field(f"g{axis}_{species}") / n
            w = self.field(f"w{axis}_{species}") / n
        return s.mass * (w - u**2) / self.meta["units"]["temperature"]

    def phase(self, name: str) -> tuple[np.ndarray, np.ndarray]:
        """Times and values of a phase-space output, indexed [time, axes in the order x1 x2 x3 v1 v2 v3]."""
        times = np.atleast_1d(self._table(f"phase/{name}.csv")["time"])
        return times, np.moveaxis(np.load(self.path / "phase" / f"{name}.npy", mmap_mode="r"), -1, 0)

    @property
    def distribution_steps(self) -> dict[str, list[int]]:
        out: dict[str, list[int]] = {s: [] for s in self.species}
        for s in self.species:
            for p in sorted((self.path / "distribution").glob(f"{s}_[0-9]*.npy")):
                step = p.stem[len(s) + 1 :]
                if step.isdigit():
                    out[s].append(int(step))
        return out

    def distribution(self, species: str, step: int = -1) -> np.ndarray:
        """The full distribution at a step (the last one by default), indexed [v1, v2, v3, x1, x2, x3]."""
        if step < 0:
            steps = self.distribution_steps[species]
            if not steps:
                raise FileNotFoundError("this run wrote no distributions (output.distribution_every)")
            step = steps[-1]
        return np.load(self.path / "distribution" / f"{species}_{step:08d}.npy", mmap_mode="r")
