"""Standard figures of a run. Each function takes a Run and returns a Matplotlib figure, or None."""

from __future__ import annotations

from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402

from nagi.run import Run  # noqa: E402

UNITS = {
    "normalized": dict(x="", t="", phi="", n="", v=""),
    "SI": dict(x=" [m]", t=" [s]", phi=" [V]", n=" [m$^{-3}$]", v=" [m/s]"),
}


def _units(run: Run) -> dict[str, str]:
    return UNITS[run.meta["units"]["name"]]


def energies(run: Run):
    h, u = run.history, _units(run)
    fig, (a, b) = plt.subplots(2, 1, sharex=True, figsize=(7, 5), layout="constrained")
    w = h["field_energy"]
    if (w > 0).any():
        a.semilogy(h["time"][w > 0], w[w > 0], color="tab:red")
    a.set_ylabel("field energy")
    for s in run.species:
        n = h[f"number_{s}"]
        b.plot(h["time"], n, label=s)
    b.set_ylabel("particles")
    b.set_xlabel("time" + u["t"])
    b.legend(frameon=False)
    return fig


def surfaces(run: Run):
    if not run.surfaces:
        return None
    u = _units(run)
    fig, (a, b) = plt.subplots(2, 1, sharex=True, figsize=(7, 5), layout="constrained")
    for name, s in run.surfaces.items():
        a.plot(s.time, s.potential, label=name)
        b.plot(s.time, s.charge, label=name)
    a.set_ylabel("mean potential" + u["phi"])
    b.set_ylabel("charge")
    b.set_xlabel("time" + u["t"])
    a.legend(frameon=False)
    return fig


def profiles(run: Run, record: int = -1):
    """Potential and densities at one output time: lines in 1D, maps in 2D, the middle plane in 3D."""
    try:
        t = run.field_times
    except OSError:
        return None
    u = _units(run)
    names = ["phi", *(f"n_{s}" for s in run.species)]
    if len(run.cells) == 1:
        fig, (a, b) = plt.subplots(2, 1, sharex=True, figsize=(7, 5), layout="constrained")
        a.plot(run.x(1), run.field("phi")[record], color="black")
        a.set_ylabel("potential" + u["phi"])
        for s in run.species:
            b.plot(run.x(1), run.field(f"n_{s}")[record], label=s)
        b.set_ylabel("density" + u["n"])
        b.set_xlabel("x1" + u["x"])
        b.legend(frameon=False)
    else:
        fig, axes = plt.subplots(1, len(names), figsize=(4.6 * len(names), 4), layout="constrained", squeeze=False)
        lo, hi = run.meta["lower"], run.meta["upper"]
        for ax, name in zip(axes[0], names, strict=True):
            a, solid = np.asarray(run.field(name)[record], float), run.solid
            if a.ndim == 3:
                a, solid = a[:, a.shape[1] // 2], solid[:, a.shape[1] // 2]
            extent = (lo[0], hi[0], lo[-1], hi[-1])
            if name == "phi":
                m = max(abs(a).max(), np.finfo(float).tiny)
                im = ax.imshow(a.T, origin="lower", extent=extent, cmap="RdBu_r", vmin=-m, vmax=m)
            else:
                im = ax.imshow(np.ma.masked_where(solid > 0, a).T, origin="lower", extent=extent, cmap="viridis")
            if solid.any():
                ax.contour((solid > 0).T.astype(float), [0.5], colors="black", linewidths=1, extent=extent)
            fig.colorbar(im, ax=ax, shrink=0.8)
            ax.set_title("potential" + u["phi"] if name == "phi" else f"density of {name[2:]}" + u["n"])
            ax.set_xlabel("x1" + u["x"])
            ax.set_ylabel(("x2" if len(run.cells) == 2 else "x3") + u["x"])
    fig.suptitle(f"time {t[record]:.6g}{u['t']}")
    return fig


def phase(run: Run, name: str, record: int = -1):
    """A two-dimensional phase-space output, over four decades."""
    entry = next(p for p in run.meta["phase"] if p["name"] == name)
    if len(entry["axes"]) != 2:
        return None
    times, f = run.phase(name)
    f = np.asarray(f[record], float)
    if f.ndim != 2 or not (f > 0).any():
        return None
    u, s = _units(run), run.species[entry["species"]]
    ends = []
    for axis in entry["axes"]:
        i = int(axis[1]) - 1
        ends += [run.meta["lower"][i], run.meta["upper"][i]] if axis[0] == "x" else [s.lower[i], s.upper[i]]
    fig, ax = plt.subplots(figsize=(7, 4.2), layout="constrained")
    norm = LogNorm(f.max() * 1e-4, f.max())
    im = ax.imshow(f.T, origin="lower", aspect="auto", extent=ends, norm=norm, cmap="viridis")
    ax.set_facecolor(im.cmap(0.0))  # cells that hold nothing at all
    fig.colorbar(im, ax=ax, label=f"f of {s.name}")
    ax.set_xlabel(entry["axes"][0] + u[entry["axes"][0][0]])
    ax.set_ylabel(entry["axes"][1] + u[entry["axes"][1][0]])
    ax.set_title(f"time {times[record]:.6g}{u['t']}")
    return fig


def figures(run: Run, directory: Path) -> list[Path]:
    """Write every figure the output allows and return the files."""
    directory.mkdir(parents=True, exist_ok=True)
    made = {"profiles": profiles(run)}
    if (run.path / "history.csv").is_file() and len(run.history["step"]) > 1:
        made |= {"energies": energies(run), "surfaces": surfaces(run)}
    for p in run.meta["phase"]:
        made[f"phase_{p['name']}"] = phase(run, p["name"])
    out = []
    for name, fig in made.items():
        if fig is None:
            continue
        path = directory / f"{name}.png"
        fig.savefig(path, dpi=150)
        plt.close(fig)
        out.append(path)
    return out
