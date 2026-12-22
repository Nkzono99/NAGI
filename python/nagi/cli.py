"""``nagi``: start an input file, look at a run.

nagi init [NAME] [-o FILE]     write a commented example input
nagi info RUN                  status, sizes and conservation of a run
nagi plot RUN [-o DIR]         the standard figures: energies, fields, surfaces, phase space
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

from nagi import Run, __version__

TEMPLATES = Path(__file__).resolve().parent / "templates"


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="nagi", description="Inputs and output of nagi-sim, the NAGI Vlasov solver.")
    p.add_argument("--version", action="version", version=f"nagi {__version__}")
    sub = p.add_subparsers(dest="command", required=True)
    names = sorted(t.stem for t in TEMPLATES.glob("*.toml"))
    c = sub.add_parser("init", help="write an example input")
    c.add_argument("name", nargs="?", default="landau_1d1v", choices=names)
    c.add_argument("-o", "--output", default="nagi.toml")
    c = sub.add_parser("info", help="status and conservation of a run")
    c.add_argument("run")
    c = sub.add_parser("plot", help="write the standard figures")
    c.add_argument("run")
    c.add_argument("-o", "--output", help="directory for the figures (default: RUN/figures)")
    a = p.parse_args(argv)
    if a.command == "init":
        return init(a.name, Path(a.output))
    try:
        run = Run(a.run)
    except FileNotFoundError as e:
        print(f"nagi: {e}", file=sys.stderr)
        return 1
    if a.command == "info":
        return info(run)
    from nagi.plot import figures

    for path in figures(run, Path(a.output) if a.output else run.path / "figures"):
        print(path)
    return 0


def init(name: str, path: Path) -> int:
    if path.exists():
        print(f"nagi: {path} exists", file=sys.stderr)
        return 1
    path.write_text((TEMPLATES / f"{name}.toml").read_text(encoding="utf-8"), encoding="utf-8")
    print(f"{path}: run it with  nagi-sim {path}")
    return 0


def info(run: Run) -> int:
    s, m = run.status, run.meta
    print(f"{m['title'] or run.path}")
    print(f"  {s['status']} at step {s['step']} of {s['steps']}, time {s['time']:.6g} (nagi-sim {m['nagi']})")
    print(
        f"  space {' x '.join(map(str, run.cells))} on {'x'.join(map(str, m['ranks']))} ranks, {m['threads']} threads"
    )
    for sp in run.species.values():
        print(f"  {sp.name}: velocity {' x '.join(map(str, sp.cells))}")
    sec = s["seconds"]
    print(f"  {sec['total']:.1f} s; {s['cell_updates_per_second'] / 1e6:.0f} million cell shifts per second")
    try:
        h = run.history
    except (OSError, ValueError):
        return 0
    if len(h["step"]) < 2:
        return 0
    e = h["total_energy"]
    print(f"  total energy {e[0]:.6g} -> {e[-1]:.6g}")
    for name in run.species:
        n = h[f"number_{name}"]
        lost = abs(h[f"lost_{name}"]).max() / max(n.max(), np.finfo(float).tiny)
        note = "  <- widen its velocity range" if lost > 1e-3 else ""
        print(f"  {name}: number {n[0]:.6g} -> {n[-1]:.6g}, lost through the velocity ends {lost:.1e}{note}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
