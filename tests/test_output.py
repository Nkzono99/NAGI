"""Files that rank 0 writes in the background."""

import os
import resource
import subprocess
from pathlib import Path

import numpy as np
from conftest import executable


def wave(steps, **output):
    return dict(
        run=dict(dt=0.01, steps=steps),
        grid=dict(cells=[512], lower=[0], upper=[4 * np.pi]),
        boundary=dict(x1="periodic"),
        species=[
            dict(name="e", charge=-1, mass=1, cells=[512], lower=[-6], upper=[6])
            | dict(maxwellian=[dict(density=1, temperature=1)], perturbation=[dict(amplitude=0.1, mode=[1])])
        ],
        output=output,
    )


def test_the_caller_does_not_wait_for_a_write_that_hangs(tmp_path):
    """The program test-writer, built next to nagi-sim."""
    env = {k: v for k, v in os.environ.items() if k != "I_MPI_PMI_LIBRARY"}
    program = Path(executable()).with_name("test-writer")
    done = subprocess.run([program, tmp_path], env=env, capture_output=True, text=True, timeout=60)
    assert done.returncode == 0, done.stdout + done.stderr


def test_every_step_is_in_the_files_when_the_run_ends(simulate):
    phase = [dict(name="all", species="e", axes=["x1", "v1"], every=1)]
    r = simulate(wave(40, history_every=1, fields_every=1, phase=phase))
    assert list(r.history["step"]) == list(range(41))
    assert r.field("phi").shape == (41, 512)
    t, f = r.phase("all")
    assert f.shape == (41, 512, 512)
    # Each record is the state of its own step.
    cell = 4 * np.pi / 512 * 12 / 512
    assert np.allclose(f.sum(axis=(1, 2)) * cell, r.history["number_e"], rtol=1e-5)
    assert np.allclose(r.field("n_e"), f.sum(axis=2) * 12 / 512, rtol=1e-5)


def test_a_write_that_fails_stops_the_run(simulate):
    """No file may pass 24 MiB here; the phase output would reach 40."""
    limit = resource.getrlimit(resource.RLIMIT_FSIZE)
    resource.setrlimit(resource.RLIMIT_FSIZE, (24 << 20, limit[1]))
    try:
        phase = [dict(name="all", species="e", axes=["x1", "v1"], every=1)]
        error = simulate(wave(40, phase=phase), ok=False)
    finally:
        resource.setrlimit(resource.RLIMIT_FSIZE, limit)
    assert "phase/all.npy: File too large" in error
