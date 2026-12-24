"""The cut of the grid among ranks: even work where bodies fill part of the domain."""

import json

import numpy as np
import pytest

STEPS = 6


def ground(cells, height=0.5, **grid):
    """An insulating ground with a pit in its middle, below a plasma."""
    n = len(cells)
    size = [0.5 * c for c in cells]
    top = height * size[-1]
    pit = [(0.4 * s, 0.6 * s) for s in size[:-1]]
    sides = {f"x{d + 1}": "periodic" for d in range(n - 1)}
    # Boxes around the pit: left and right along x1, then before and behind along x2.
    boxes = [([-1.0] * (n - 1), [pit[0][0], *[99.0] * (n - 2)]), ([pit[0][1], *[-1.0] * (n - 2)], [99.0] * (n - 1))]
    if n == 3:
        boxes += [([-1.0, -1.0], [99.0, pit[1][0]]), ([-1.0, pit[1][1]], [99.0, 99.0])]
    v = dict(cells=[12] * n, lower=[-5.0] * n, upper=[5.0] * n, mass=1)
    return dict(
        run=dict(dt=0.1, steps=STEPS),
        grid=dict(cells=cells, lower=[0.0] * n, upper=size) | grid,
        boundary=sides
        | {
            f"x{n}_lower": dict(particles="absorb", field="potential"),
            f"x{n}_upper": dict(particles="reservoir", field="potential"),
        },
        species=[dict(name="e", charge=-1, maxwellian=[dict(density=1, temperature=1)]) | v],
        background=dict(charge_density=0.5),
        body=[
            dict(name=f"ground{k}", shape="box", lower=[*lo, -1.0], upper=[*hi, top], material="insulator")
            for k, (lo, hi) in enumerate(boxes)
        ],
        output=dict(fields_every=STEPS),
    )


def fluid_cells(run):
    """Fluid cells of each block."""
    borders = json.loads((run.path / "run.json").read_text())["borders"]
    counts = np.load(run.path / "solid.npy") == 0
    counts = counts.astype(int).reshape([b[-1] for b in borders])
    for d, b in enumerate(borders):
        counts = np.add.reduceat(counts, b[:-1], axis=d)
    return counts, borders


@pytest.mark.mpi
@pytest.mark.parametrize(
    "cells, ranks, cut",
    [([40, 48], 4, None), ([40, 48], 4, [1, 4]), ([40, 48], 6, [2, 3]), ([20, 20, 24], 8, [2, 2, 2])],
)
def test_blocks_share_the_fluid_and_give_the_same_result(simulate, cells, ranks, cut):
    whole = simulate(ground(cells))
    grid = dict(ranks=cut) if cut else {}
    shared = simulate(ground(cells, **grid), ranks=ranks, threads=1)
    even = simulate(ground(cells, balance=False, ranks=cut or [1, 4]), ranks=ranks, threads=1)
    counts, _ = fluid_cells(shared)
    old, borders = fluid_cells(even)
    assert counts.max() < 1.15 * counts.mean()
    assert old.max() > 1.25 * old.mean()
    assert all(np.ptp(np.diff(b)) <= 1 for b in borders)
    for run in (shared, even):
        for key in ("field_energy", "kinetic_energy", "number_e"):
            assert np.allclose(whole.history[key], run.history[key], rtol=1e-6), key
        assert np.allclose(whole.field("phi"), run.field("phi"), atol=1e-5)
        assert np.allclose(whole.field("n_e"), run.field("n_e"), atol=1e-6)


@pytest.mark.mpi
def test_a_block_without_fluid(simulate):
    """The lowest of four even blocks lies in the ground."""
    config = ground([20, 40], height=0.5, ranks=[1, 4], balance=False)
    config["body"].append(dict(name="floor", shape="box", lower=[-1.0, -1.0], upper=[99.0, 5.0], material="insulator"))
    split = simulate(config, ranks=4, threads=2)
    counts, _ = fluid_cells(split)
    assert counts.min() == 0
    del config["grid"]["ranks"]
    whole = simulate(config)
    assert np.allclose(whole.field("n_e"), split.field("n_e"), atol=1e-6)


@pytest.mark.mpi
def test_without_bodies_the_cut_is_even(simulate):
    config = ground([23, 26])
    del config["body"]
    _, borders = fluid_cells(simulate(config, ranks=6, threads=1))
    assert all(np.ptp(np.diff(b)) <= 1 for b in borders)


@pytest.mark.mpi
def test_resume_on_borders_that_moved(simulate, tmp_path):
    whole = simulate(ground([40, 48]))
    config = ground([40, 48], balance=False, ranks=[2, 2])
    config["run"]["steps"] = 3
    config["output"]["checkpoint_every"] = 3
    part = tmp_path / "part"
    simulate(config, where=part, ranks=4, threads=1)
    config = ground([40, 48])
    again = simulate(config, where=part, args=["--resume"], ranks=4, threads=1)
    assert np.allclose(whole.history["field_energy"], again.history["field_energy"], rtol=1e-6)
