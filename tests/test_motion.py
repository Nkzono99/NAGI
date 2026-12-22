"""Particles that feel given fields only: a density too low to matter."""

import numpy as np
import pytest

THIN = 1e-12


def gas(vdim, drift, nv=48, vmax=6.0, **extra):
    return (
        dict(
            name="e",
            charge=-1,
            mass=1,
            cells=[nv] * vdim,
            lower=[-vmax] * vdim,
            upper=[vmax] * vdim,
            maxwellian=[dict(density=THIN, drift=drift, temperature=1)],
        )
        | extra
    )


def box(species, dt, steps, **external):
    return dict(
        run=dict(dt=dt, steps=steps),
        grid=dict(cells=[8], lower=[0], upper=[8]),
        boundary=dict(x1="periodic"),
        external=external,
        species=[species],
    )


def velocity(r, axis):
    return r.history[f"p{axis}_e"] / r.history["number_e"]


def test_gyration_is_exact(simulate):
    """Electrons turn from v1 towards v2 = +, at the rate B: dv/dt = -v x B."""
    r = simulate(box(gas(2, [1.0, 0.0]), 0.2, 60, b=[0, 0, 1.0]))
    t = r.history["time"]
    assert np.allclose(velocity(r, 1), np.cos(t), atol=2e-3)
    assert np.allclose(velocity(r, 2), np.sin(t), atol=2e-3)
    assert abs(r.history["kinetic_e"] / r.history["kinetic_e"][0] - 1).max() < 2e-3


def test_drift_across_the_field(simulate):
    """E along x1 and B along x3 give the drift E x B / B^2 = -E/B along x2."""
    r = simulate(box(gas(2, [0.0, -0.5]), 0.2, 100, e=[0.5, 0, 0], b=[0, 0, 1.0]))
    assert abs(velocity(r, 1)).max() < 1e-3
    assert np.allclose(velocity(r, 2), -0.5, atol=1e-3)


@pytest.mark.parametrize("b", [[1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0], [0.6, 0, 0.8], [0.48, 0.6, 0.64]])
def test_gyration_in_three_velocities(simulate, b):
    u = np.array([0.8, -0.3, 0.5])
    r = simulate(box(gas(3, u.tolist(), nv=24), 0.1, 40, b=b))
    t = r.history["time"][:, None]
    n = np.array(b)
    along = n * (u @ n)
    # Charge -1: rotation about +b, u(t) = along + across cos t - (across x b) sin t.
    want = along + (u - along) * np.cos(t) - np.cross(u, n) * np.sin(t)
    got = np.stack([velocity(r, i) for i in (1, 2, 3)], axis=1)
    assert abs(got - want).max() < 5e-3


def test_flux_to_an_absorbing_wall(simulate):
    """A reservoir facing an absorbing wall without fields delivers n v_t / sqrt(2 pi)."""
    config = box(gas(1, [0.0], nv=96), 0.1, 400)
    config["boundary"] = dict(
        x1_lower=dict(particles="absorb", field="potential"),
        x1_upper=dict(particles="reservoir", field="potential"),
    )
    r = simulate(config)
    s = r.surfaces["x1_lower"]
    rate = np.polyfit(s.time[200:], s.absorbed["e"][200:], 1)[0]
    assert abs(rate / (THIN / np.sqrt(2 * np.pi)) - 1) < 2e-3
    assert abs(r.history["lost_e"]).max() < 1e-7 * THIN * 8


def test_particles_travel_many_cells_per_step(simulate):
    """The result does not depend on the Courant number when nothing accelerates them."""

    def run(dt, steps):
        s = gas(1, [1.0], perturbation=[dict(amplitude=0.5, mode=[1])])
        c = box(s, dt, steps)
        c["grid"] = dict(cells=[64], lower=[0], upper=[8])
        c["output"] = dict(fields_every=steps)
        return simulate(c).field("n_e")[-1]

    assert np.allclose(run(0.02, 40), run(0.8, 1), atol=2e-5 * THIN)


def test_emission_flux(simulate):
    config = box(gas(1, [0.0], empty=True), 0.1, 50)
    config["boundary"] = dict(
        x1_lower=dict(particles="absorb", field="potential"), x1_upper=dict(particles="absorb", field="potential")
    )
    config["emission"] = [dict(surface="x1_lower", species="e", flux=THIN, temperature=1)]
    r = simulate(config)
    s = r.surfaces
    assert np.allclose(s["x1_lower"].emitted["e"], THIN * s["x1_lower"].time, rtol=1e-12)
    # What left the wall is in the box or in the other wall.
    inside = r.history["number_e"] + s["x1_upper"].absorbed["e"] + s["x1_lower"].absorbed["e"]
    assert np.allclose(inside, THIN * s["x1_lower"].time, rtol=1e-9)
