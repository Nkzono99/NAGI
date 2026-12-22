"""Three space and three velocity dimensions."""

import numpy as np
import pytest
from test_field import field_only, gas, plates

L = 4 * np.pi


def wave(cells, nv, mode, steps=20):
    n = len(cells)
    return dict(
        run=dict(dt=0.1, steps=steps),
        grid=dict(cells=cells, lower=[0.0] * n, upper=[L if m else 3.0 for m in mode]),
        boundary={f"x{d + 1}": "periodic" for d in range(n)},
        species=[
            dict(
                name="e",
                charge=-1,
                mass=1,
                cells=nv,
                lower=[-6.0] * n,
                upper=[6.0] * n,
                maxwellian=[dict(density=1, temperature=1)],
                perturbation=[dict(amplitude=0.1, mode=mode)],
            )
        ],
        poisson=dict(tolerance=1e-12),
        output=dict(fields_every=10),
    )


@pytest.mark.parametrize("axis", [0, 1, 2])
def test_a_plane_wave_is_the_same_along_every_axis(simulate, axis):
    """A 3D3V wave along one axis is the 1D1V wave: the other dimensions carry nothing."""
    line = simulate(wave([16], [32], [1]))
    cells, nv, mode = [6, 6, 6], [8, 8, 8], [0, 0, 0]
    cells[axis], nv[axis], mode[axis] = 16, 32, 1
    box = simulate(wave(cells, nv, mode))
    phi = np.moveaxis(np.asarray(box.field("phi")), axis + 1, 1)
    want = np.asarray(line.field("phi"))
    assert abs(want).max() > 0.05
    assert abs(phi - want[:, :, None, None]).max() < 1e-6
    flux = np.moveaxis(np.asarray(box.field(f"g{axis + 1}_e")), axis + 1, 1)
    assert abs(flux - np.asarray(line.field("g1_e"))[:, :, None, None]).max() < 1e-6


def test_concentric_spheres(simulate, tmp_path):
    """Potential between spherical conductors, a b / (b - a) (1/r - 1/b), and the charge that goes with it."""
    n, a, b = 40, 1.0, 3.5
    x = (np.arange(n) + 0.5) / n * 8 - 4
    radius = np.sqrt(sum(g**2 for g in np.meshgrid(x, x, x, indexing="ij")))
    np.save(tmp_path / "shell.npy", (radius > b).astype(np.uint8))
    body = [
        dict(name="ball", shape="sphere", center=[4.0] * 3, radius=a, material="conductor", potential=1.0),
        dict(name="shell", shape="mask", file="shell.npy", material="conductor", potential=0.0),
    ]
    boundary = plates(0.0) | plates(0.0, 2) | plates(0.0, 3)
    r = simulate(field_only([n] * 3, [8.0] * 3, boundary, gas(3), body=body), where=tmp_path, threads=4)
    between = (radius > 1.5) & (radius < 3.0)
    want = a * b / (b - a) * (1 / radius - 1 / b)
    assert abs(r.field("phi")[0] - want)[between].max() < 0.03
    assert abs(r.surfaces["ball"].charge[-1] / (4 * np.pi * a * b / (b - a)) - 1) < 0.05


def lit_ball(steps=6):
    config = wave([14, 12, 12], [10, 10, 10], [0, 0, 0], steps)
    config["grid"]["upper"] = [7.0, 6.0, 6.0]
    side = dict(particles="reservoir", field="potential")
    config["boundary"] = dict(x1_lower=side, x1_upper=side, x2="periodic", x3="periodic")
    config["species"][0]["perturbation"] = []
    config["species"][0]["lower"] = [-5.0] * 3
    config["species"][0]["upper"] = [5.0] * 3
    config["background"] = dict(charge_density=1.0)
    config["body"] = [dict(name="ball", shape="sphere", center=[3.0, 3.0, 3.0], radius=1.2, material="conductor")]
    config["emission"] = [dict(surface="ball", species="e", flux=0.3, temperature=0.5, direction=[1.0, 0.3, 0.2])]
    config["external"] = dict(b=[0.1, 0.2, 0.3])
    return config


def test_charge_of_a_floating_ball(simulate):
    r = simulate(lit_ball())
    ball, h = r.surfaces["ball"], r.history
    assert np.allclose(ball.charge, ball.emitted["e"] - ball.absorbed["e"], atol=1e-10)
    ends = [r.surfaces[f] for f in ("x1_lower", "x1_upper")]
    into = ball.emitted["e"] + sum(f.emitted["e"] for f in ends)
    out = ball.absorbed["e"] + sum(f.absorbed["e"] for f in ends)
    assert np.allclose(h["number_e"], h["number_e"][0] + into - out - h["lost_e"], rtol=1e-12)
    assert ball.absorbed["e"][-1] > 0.1


@pytest.mark.mpi
@pytest.mark.parametrize("cut", [[2, 1, 1], [1, 2, 2], [2, 1, 2]])
def test_ranks_do_not_change_a_3d_run(simulate, cut):
    a = simulate(lit_ball())
    config = lit_ball()
    config["grid"]["ranks"] = cut
    b = simulate(config, ranks=int(np.prod(cut)), threads=1)
    for key in ("field_energy", "kinetic_energy", "number_e", "p2_e", "l2_e"):
        assert np.allclose(a.history[key], b.history[key], rtol=1e-7, atol=1e-7), key
    assert np.allclose(a.field("phi"), b.field("phi"), atol=1e-6)
