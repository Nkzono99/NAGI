"""Bodies in the plasma: charge budgets, light, restarts and cuts of the grid."""

import numpy as np
import pytest


def plasma(nv=16, mi=25.0):
    vi = 5 / np.sqrt(mi)
    return [
        dict(
            name="e",
            charge=-1,
            mass=1,
            cells=[nv, nv],
            lower=[-5.0, -5.0],
            upper=[5.0, 5.0],
            maxwellian=[dict(density=1, temperature=1)],
        ),
        dict(
            name="i",
            charge=1,
            mass=mi,
            cells=[nv, nv],
            lower=[-vi - 0.3, -vi],
            upper=[vi + 0.3, vi],
            maxwellian=[dict(density=1, drift=[0.1, 0.0], temperature=1)],
        ),
    ]


def scene(steps=30, material="conductor", **run):
    return dict(
        run=dict(dt=0.1, steps=steps) | run,
        grid=dict(cells=[24, 20], lower=[0.0, 0.0], upper=[12.0, 10.0]),
        boundary=dict(
            x1_lower=dict(particles="reservoir", field="potential"),
            x1_upper=dict(particles="reservoir", field="potential"),
            x2="periodic",
        ),
        species=plasma(),
        body=[
            dict(name="probe", shape="sphere", center=[5.0, 5.0], radius=1.6, material=material),
            dict(name="wire", shape="box", lower=[9.0, 2.0], upper=[10.0, 3.0], material="conductor", potential=-1.0),
        ],
        emission=[dict(surface="probe", species="e", flux=0.3, temperature=1.0, direction=[1.0, 0.5, 0.0])],
        output=dict(fields_every=10, checkpoint_every=10),
    )


@pytest.mark.parametrize("material", ["conductor", "insulator"])
def test_charge_budget(simulate, material):
    """The charge of a conductor comes from the field on its surface, that of an insulator from its
    faces. Both must be what the body collected; a conductor held at a potential has a supply instead."""
    r = simulate(scene(material=material))
    s = r.surfaces["probe"]
    net = s.emitted["e"] - s.absorbed["e"] + s.absorbed["i"] - s.emitted["i"]
    assert np.allclose(s.charge, net, atol=1e-12)
    assert abs(s.charge[-1]) > 1
    assert np.all(r.surfaces["wire"].potential == -1)
    for s in "ei":
        assert abs(r.history[f"lost_{s}"]).max() < 2e-4 * r.history[f"number_{s}"][0]
    assert np.all(np.asarray(r.field("n_e")) >= 0)
    assert np.all(np.asarray(r.field("n_e"))[:, r.solid > 0] == 0)
    if material == "conductor":
        inside = np.asarray(r.field("phi"))[-1][r.solid == 1]
        assert np.ptp(inside) == 0


@pytest.mark.parametrize("direction", [None, [1.0, 0.0, 0.0], [1.0, 0.5, 0.0], [1.0, 1.0, 0.0]])
def test_light_falls_on_the_smooth_body(simulate, direction):
    """A staircase emits what the circle it stands for would: flux times its width across the light,
    or times its circumference without a direction."""
    config = scene(steps=2)
    config["grid"]["cells"] = [96, 80]
    config["species"] = [plasma()[0] | dict(empty=True)]
    config["emission"][0].update(flux=1e-9, direction=direction)
    if direction is None:
        del config["emission"][0]["direction"]
    r = simulate(config)
    rate = r.surfaces["probe"].emitted["e"][-1] / r.history["time"][-1]
    assert abs(rate / (1e-9 * 1.6 * (2 if direction else 2 * np.pi)) - 1) < 0.02


def test_lit_insulating_cylinder_charges_smoothly(simulate):
    """Steps of a lit insulating circle must not charge against each other: with the light taken face
    by face, the upright ones next to the terminator went negative and the lit ones ran away."""
    v = 5.5 * np.sqrt(0.22)
    config = dict(
        run=dict(dt=0.1, steps=400),
        grid=dict(cells=[20, 40], lower=[0.0, 0.0], upper=[4.0, 8.0]),
        boundary=dict(
            x1_lower=dict(particles="reflect", field="field"),
            x1_upper=dict(particles="reflect", field="field"),
            x2_lower=dict(particles="reservoir", field="potential"),
            x2_upper=dict(particles="reservoir", field="potential"),
        ),
        species=plasma(nv=24)
        + [dict(name="p", charge=-1, mass=1, cells=[24, 24], lower=[-v, -v], upper=[v, v], empty=True)],
        body=[dict(name="rock", shape="sphere", center=[0.0, 4.0], radius=1.0, material="insulator")],
        emission=[dict(surface="rock", species="p", flux=4.2, temperature=0.22, direction=[0.0, -1.0, 0.0])],
        output=dict(fields_every=400),
    )
    config["species"][1].update(lower=[-1.3, -1.3], upper=[1.3, 1.3])
    r = simulate(config)
    late = r.history["step"] > 150
    assert r.history["phi_max"][late].max() < 0.6
    assert abs(r.history["lost_p"]).max() < 1e-4 * r.history["number_p"][-1]


def test_shadow(simulate):
    """A wall of light behind a wide plate stays dark."""
    config = scene(steps=2)
    config["body"] = [
        dict(name="probe", shape="box", lower=[8.0, 0.0], upper=[9.0, 10.0], material="insulator"),
        dict(name="screen", shape="box", lower=[3.0, 0.0], upper=[4.0, 5.0], material="insulator"),
    ]
    config["emission"][0]["direction"] = [1.0, 0.0, 0.0]
    r = simulate(config)
    assert np.isclose(r.surfaces["probe"].emitted["e"][-1], 0.3 * 5.0 * 0.2)


@pytest.mark.parametrize("material", ["conductor", "insulator"])
def test_resume_repeats_the_run_exactly(simulate, tmp_path, material):
    whole = simulate(scene(30, material))
    part = tmp_path / "part"
    simulate(scene(20, material), where=part)
    again = simulate(scene(30, material), where=part, args=["--resume"])
    for name in ("history.csv", "surfaces.csv", "fluxes.csv", "fields/steps.csv"):
        assert (whole.path / name).read_text() == (again.path / name).read_text(), name
    assert np.array_equal(whole.field("phi"), again.field("phi"))


def test_threads_do_not_change_the_result(simulate):
    a = simulate(scene(10), threads=1)
    b = simulate(scene(10), threads=2)
    assert (a.path / "history.csv").read_text() == (b.path / "history.csv").read_text()


@pytest.mark.mpi
@pytest.mark.parametrize("cut", [[2, 1], [1, 2], [2, 2], [3, 2]])
@pytest.mark.parametrize("material", ["conductor", "insulator"])
def test_ranks_do_not_change_the_result(simulate, cut, material):
    a = simulate(scene(10, material))
    config = scene(10, material)
    config["grid"]["ranks"] = cut
    b = simulate(config, ranks=int(np.prod(cut)), threads=1)
    for key in ("field_energy", "kinetic_energy", "phi_min", "number_e", "p1_i", "l2_e"):
        assert np.allclose(a.history[key], b.history[key], rtol=1e-6, atol=1e-7), key
    assert np.allclose(a.field("phi"), b.field("phi"), atol=1e-5)
    assert np.allclose(a.field("n_e"), b.field("n_e"), atol=1e-6)


@pytest.mark.mpi
def test_resume_on_another_cut(simulate, tmp_path):
    whole = simulate(scene(20))
    part = tmp_path / "part"
    simulate(scene(10), where=part)
    again = simulate(scene(20), where=part, args=["--resume"], ranks=4, threads=1)
    assert np.allclose(whole.history["field_energy"], again.history["field_energy"], rtol=1e-6)


@pytest.mark.parametrize(
    "change, message",
    [
        (lambda c: c["run"].update(dtt=1), 'unknown key "dtt" in run'),
        (lambda c: c["body"][0].update(potentail=0), 'unknown key "potentail"'),
        (lambda c: c["emission"][0].update(surface="prob"), "neither a body nor a domain face"),
        (lambda c: c.update(external=dict(b=[1.0, 0, 0])), "can only point along x3"),
        (lambda c: c["run"].update(dt=5.0), "use fewer ranks or a smaller dt"),
    ],
)
def test_input_errors_are_named(simulate, change, message):
    config = scene()
    change(config)
    assert message in simulate(config, ok=False)


def test_a_run_continues_from_another(simulate, tmp_path):
    """run.resume_from reads the checkpoint of another run and starts new tables."""
    whole = simulate(scene(30))
    first = simulate(scene(20))
    config = scene(30)
    config["run"]["resume_from"] = str(first.path)
    second = simulate(config)
    assert second.history["step"][0] == 21
    assert np.array_equal(whole.history["field_energy"][21:], second.history["field_energy"])
    assert np.array_equal(whole.surfaces["probe"].absorbed["e"][21:], second.surfaces["probe"].absorbed["e"])
