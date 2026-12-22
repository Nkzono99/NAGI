"""Inputs for speed measurements: python bench/make_case.py DIR"""

import sys
from pathlib import Path

CASE = """# {name}
[run]
dt = 0.1
steps = {steps}
[grid]
cells = {cells}
lower = {xlo}
upper = {xhi}
{ranks}
[boundary]
{boundary}
[[species]]
name = "electron"
charge = -1
mass = 1
cells = {nv}
lower = {vlo}
upper = {vhi}
[[species.maxwellian]]
density = 1
temperature = 1
[[species.perturbation]]
amplitude = 0.05
mode = {mode}
[output]
history_every = 0
"""


def write(directory: Path, name: str, cells, nv, steps, ranks=None):
    n, m = len(cells), len(nv)
    text = CASE.format(
        name=name,
        steps=steps,
        cells=list(cells),
        xlo=[0.0] * n,
        xhi=[c * 0.25 for c in cells],
        ranks=f"ranks = {list(ranks)}" if ranks else "",
        boundary="\n".join(f'x{d + 1} = "periodic"' for d in range(n)),
        nv=list(nv),
        vlo=[-6.0] * m,
        vhi=[6.0] * m,
        mode=[1] * n,
    )
    (directory / f"{name}.toml").write_text(text + f'directory = "out_{name}"\n')


if __name__ == "__main__":
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    write(out, "strong_2d2v", [256, 256], [64, 64], 5)
    write(out, "strong_2d3v", [48, 48], [48, 48, 48], 5)
    write(out, "strong_3d3v", [24, 24, 24], [24, 24, 24], 5)
