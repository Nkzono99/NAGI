"""Waves against linear theory."""

import numpy as np
from theory import damped_oscillation, mode

L = 4 * np.pi


def electrons(vdim, nv=64, vmax=6.0, **extra):
    s = dict(name="e", charge=-1, mass=1, cells=[nv] * vdim, lower=[-vmax] * vdim, upper=[vmax] * vdim)
    s["maxwellian"] = [dict(density=1, temperature=1)]
    return s | extra


def test_landau_damping(simulate):
    r = simulate(
        dict(
            run=dict(dt=0.1, end_time=30),
            grid=dict(cells=[48], lower=[0], upper=[L]),
            boundary=dict(x1="periodic"),
            species=[electrons(1, 128, perturbation=[dict(amplitude=0.01, mode=[1])])],
        )
    )
    w = mode(0.5, [(1, 0, 1)], 1.4 - 0.15j)
    gamma, omega = damped_oscillation(r.history["time"], r.history["field_energy"], 1, 25)
    assert abs(gamma - w.imag) < 0.002
    assert abs(omega - w.real) < 0.005
    e = r.history["total_energy"]
    assert abs(e / e[0] - 1).max() < 1e-6
    assert abs(r.history["number_e"] / r.history["number_e"][0] - 1).max() < 1e-8


def test_landau_damping_oblique_2d(simulate):
    """The same wave along the diagonal of a 2D2V box."""
    box = L * np.sqrt(2)
    r = simulate(
        dict(
            run=dict(dt=0.1, end_time=16),
            grid=dict(cells=[24, 24], lower=[0, 0], upper=[box, box]),
            boundary=dict(x1="periodic", x2="periodic"),
            species=[electrons(2, 48, perturbation=[dict(amplitude=0.01, mode=[1, 1])])],
        )
    )
    w = mode(0.5, [(1, 0, 1)], 1.4 - 0.15j)
    gamma, omega = damped_oscillation(r.history["time"], r.history["field_energy"], 1, 15)
    assert abs(gamma - w.imag) < 0.006
    assert abs(omega - w.real) < 0.015


def test_two_stream_growth(simulate):
    k, u, vt = 0.2, 3.0, 1.0
    beams = [(0.5, u, vt), (0.5, -u, vt)]
    w = mode(k, beams, 0.001 + 0.2j)
    maxwellian = [dict(density=n, drift=[v], temperature=vt**2) for n, v, vt in beams]
    s = electrons(1, 128, 10.0, perturbation=[dict(amplitude=1e-5, mode=[1])]) | dict(maxwellian=maxwellian)
    r = simulate(
        dict(
            run=dict(dt=0.1, end_time=40),
            grid=dict(cells=[64], lower=[0], upper=[2 * np.pi / k]),
            boundary=dict(x1="periodic"),
            species=[s],
        )
    )
    t, e = r.history["time"], r.history["field_energy"]
    late = (t > 20) & (t < 35)
    rate = np.polyfit(t[late], np.log(e[late]), 1)[0] / 2
    assert abs(rate / w.imag - 1) < 0.02


def test_reflecting_walls_match_a_mirror_symmetric_periodic_box(simulate):
    def run(boundary):
        return simulate(
            dict(
                run=dict(dt=0.1, end_time=10),
                grid=dict(cells=[32], lower=[0], upper=[L]),
                boundary=boundary,
                species=[electrons(1, perturbation=[dict(amplitude=0.1, mode=[1])])],
            )
        )

    wall = dict(particles="reflect", field="field")
    a = run(dict(x1="periodic")).history
    b = run(dict(x1_lower=wall, x1_upper=wall)).history
    assert np.allclose(a["field_energy"], b["field_energy"], rtol=1e-9, atol=1e-14)
    assert np.allclose(a["kinetic_energy"], b["kinetic_energy"], rtol=1e-11)


def test_background_replaces_heavy_ions(simulate):
    """Electrons over [background] and electrons over ions too heavy to move are the same plasma, here
    between two walls at a given potential, where nothing neutralises the charge by itself."""

    def run(**more):
        s = electrons(1, 64, perturbation=[dict(amplitude=0.05, mode=[1])])
        ends = dict(particles="reservoir", field="potential")
        return simulate(
            dict(
                run=dict(dt=0.1, steps=30),
                grid=dict(cells=[32], lower=[0], upper=[L]),
                boundary=dict(x1_lower=ends, x1_upper=ends),
                output=dict(fields_every=10),
                species=[s, *more.pop("ions", [])],
            )
            | more
        )

    heavy = dict(name="i", charge=1, mass=1e12, cells=[16], lower=[-8e-6], upper=[8e-6])
    a = run(background=dict(charge_density=1.0))
    b = run(ions=[heavy | dict(maxwellian=[dict(density=1, temperature=1)])])
    assert abs(a.field("phi")).max() > 0.01
    assert np.allclose(a.field("phi"), b.field("phi"), atol=1e-4)
