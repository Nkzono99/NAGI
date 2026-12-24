"""The Poisson solver, seen through runs of zero steps."""

import numpy as np

THIN = 1e-14


def gas(ndim, density=THIN, **extra):
    v = max(ndim, 1)
    return (
        dict(
            name="e",
            charge=-1,
            mass=1,
            cells=[8] * v,
            lower=[-4.0] * v,
            upper=[4.0] * v,
            maxwellian=[dict(density=density, temperature=1)],
        )
        | extra
    )


def field_only(cells, upper, boundary, species, **more):
    n = len(cells)
    return (
        dict(
            run=dict(dt=0.01, steps=0),
            grid=dict(cells=cells, lower=[0.0] * n, upper=upper),
            boundary=boundary,
            poisson=dict(tolerance=1e-12),
            species=[species],
            output=dict(fields_every=1),
        )
        | more
    )


def plates(value, axis=1):
    return {
        f"x{axis}_lower": dict(particles="absorb", field="potential"),
        f"x{axis}_upper": dict(particles="absorb", field="potential", value=value),
    }


def test_periodic_mode_converges_at_second_order(simulate):
    error = []
    for n in (12, 24):
        s = gas(2, 1.0, perturbation=[dict(amplitude=0.1, mode=[1, 1])])
        r = simulate(field_only([n, 2 * n], [6.0, 8.0], dict(x1="periodic", x2="periodic"), s))
        x, y = np.meshgrid(r.x(1), r.x(2), indexing="ij")
        k = 2 * np.pi * np.array([1 / 6, 1 / 8])
        want = -0.1 * np.cos(k[0] * x + k[1] * y) / (k @ k)
        error.append(abs(r.field("phi")[0] - want).max())
    assert 3.3 < error[0] / error[1] < 4.7


def test_dielectric_slab_between_plates(simulate):
    """The potential is piecewise linear, with the slope in the slab lower by its permittivity."""
    for ndim in (1, 2):
        cells, upper = [40, 6][:ndim], [4.0, 1.0][:ndim]
        body = dict(
            name="slab",
            shape="box",
            lower=[1.0, -9.0][:ndim],
            upper=[2.0, 9.0][:ndim],
            material="insulator",
            permittivity=5.0,
        )
        boundary = plates(1.0) | (dict(x2="periodic") if ndim == 2 else {})
        r = simulate(field_only(cells, upper, boundary, gas(ndim), body=[body]))
        slope = 1.0 / (1 + 1 / 5 + 2)
        want = np.interp(r.x(1), [0, 1, 2, 4], np.array([0, 1, 1.2, 3.2]) * slope)
        phi = r.field("phi")[0].reshape(40, -1)
        assert np.allclose(phi, want[:, None], atol=1e-6)


def test_floating_conductor_takes_the_potential_of_its_place(simulate):
    """An uncharged thin conductor across the gap floats where the potential was."""
    body = dict(name="foil", shape="box", lower=[0.9, -9.0], upper=[1.1, 9.0], material="conductor")
    r = simulate(field_only([40, 6], [4.0, 1.0], plates(1.0) | dict(x2="periodic"), gas(2), body=[body]))
    # Field-free inside, so the rest of the gap (3.8) carries the voltage.
    assert np.isclose(r.surfaces["foil"].potential[0], 0.9 / 3.8, atol=1e-6)


def test_coaxial_conductors(simulate):
    """Potential between circular conductors: logarithmic, up to the staircase of the grid."""
    n = 80
    x = (np.arange(n) + 0.5) / n * 8 - 4

    body = [
        dict(name="rod", shape="sphere", center=[4.0, 4.0], radius=1.0, material="conductor", potential=1.0),
        dict(name="shell", shape="mask", file="shell.npy", material="conductor", potential=0.0),
    ]
    boundary = plates(0.0) | plates(0.0, 2)
    config = field_only([n, n], [8.0, 8.0], boundary, gas(2), body=body)
    import pathlib
    import tempfile

    where = pathlib.Path(tempfile.mkdtemp())
    np.save(where / "shell.npy", (np.hypot(*np.meshgrid(x, x, indexing="ij")) > 3.5).astype(np.uint8))
    r = simulate(config, where=where)
    radius = np.hypot(*np.meshgrid(x, x, indexing="ij"))
    between = (radius > 1.4) & (radius < 3.1)
    want = np.log(3.5 / radius) / np.log(3.5)
    assert abs(r.field("phi")[0] - want)[between].max() < 0.02


def test_surface_charge_on_an_insulating_wall(simulate):
    """Electrons collected by a floating wall make the field -N/eps0 there."""
    s = dict(
        name="e",
        charge=-1,
        mass=1,
        cells=[64],
        lower=[-6.0],
        upper=[6.0],
        maxwellian=[dict(density=1e-3, temperature=1)],
    )
    r = simulate(
        dict(
            run=dict(dt=0.1, steps=100),
            grid=dict(cells=[40], lower=[0.0], upper=[10.0]),
            boundary=dict(
                x1_lower=dict(particles="absorb", field="floating"),
                x1_upper=dict(particles="reservoir", field="potential"),
            ),
            species=[s],
            output=dict(fields_every=100),
        )
    )
    wall = r.surfaces["x1_lower"]
    assert np.allclose(wall.charge, -wall.absorbed["e"], rtol=1e-12)
    # Gauss: the field above the wall is its charge plus the volume charge below.
    e, rho, dx = r.field("e1")[-1], r.field("rho")[-1], 0.25
    want = wall.charge[-1] + np.cumsum(rho) * dx - 0.5 * rho * dx
    assert np.allclose(e, want, rtol=1e-5)


def test_iterations_do_not_grow_with_the_grid(simulate):
    """Bodies, permittivity and long cells included."""
    wall = dict(particles="absorb", field="potential")
    sides = dict(x1_lower=wall, x1_upper=wall, x2="periodic")
    rock = dict(name="rock", shape="sphere", center=[3.0, 3.0], radius=1.5, material="insulator", permittivity=5.0)
    rod = dict(name="rod", shape="sphere", center=[7.0, 5.0], radius=1.0, material="conductor", potential=1.0)
    for cells in ([32, 32], [256, 256], [30, 210]):
        config = field_only(cells, [10.0, 8.0], sides, gas(2), body=[rock, rod])
        config["poisson"]["tolerance"] = 1e-8
        assert 0 < simulate(config).history["poisson_iterations"][0] <= 25, cells
