"""A plasma against a floating wall, where orbit theory gives the wall potential."""

import numpy as np


def test_floating_wall_potential(simulate):
    """Ions arrive as a beam of flux n u. Electrons that enter as a half-Maxwellian at zero
    potential reach the wall with the flux n v_t / sqrt(2 pi) exp(phi_w / T). In the steady state
    both are equal, whatever the profile between them, as long as it is monotonic."""
    u, mass = 0.2, 100.0
    r = simulate(
        dict(
            run=dict(dt=0.1, end_time=400),
            grid=dict(cells=[100], lower=[0.0], upper=[20.0]),
            boundary=dict(
                x1_lower=dict(particles="absorb", field="floating"),
                x1_upper=dict(particles="reservoir", field="potential"),
            ),
            species=[
                dict(
                    name="e", charge=-1, mass=1, cells=[128], lower=[-6.0], upper=[6.0],
                    maxwellian=[dict(density=1, temperature=1)],
                ),
                dict(
                    name="i", charge=1, mass=mass, cells=[96], lower=[-0.4], upper=[0.0],
                    maxwellian=[dict(density=1, drift=[-u], temperature=0.02)],
                ),
            ],
            output=dict(history_every=10, fields_every=100),
        )
    )  # fmt: skip
    wall = r.surfaces["x1_lower"]
    late = wall.time > 300
    want = np.log(np.sqrt(2 * np.pi) * u)
    assert abs(wall.potential[late].mean() - want) < 0.01
    rate = {s: np.polyfit(wall.time[late], wall.absorbed[s][late], 1)[0] for s in "ei"}
    assert abs(rate["i"] / u - 1) < 0.01
    assert abs(rate["e"] / rate["i"] - 1) < 0.01
