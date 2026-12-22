---
name: nagi-runops
description: Set up, size, run, continue and check NAGI (Vlasov-Poisson solver, nagi-sim) under runops. Use when a runops project has a `nagi` simulator and a question comes up about a case, a parameter, the grid, memory, the MPI layout, continuation or the output.
---

# NAGI under runops

Respond in the user's language. Keep TOML keys, commands and paths unchanged.

One run is one `nagi-sim input/nagi.toml` under the job's MPI launcher, with the run directory as the
working directory. Everything it writes is in `work/output/`; runops sets `output.directory`, so leave
that key alone.

## The executable

`pip install` brings the Python side only. Build nagi-sim in a NAGI checkout (`scripts/build.sh`) and name it:

```toml
[simulators.nagi]
adapter = "nagi"
package = "/path/to/NAGI"
resolver_mode = "local_executable"
executable = "/path/to/NAGI/build/release/bin/nagi-sim"
```

`runo init nagi=...` writes `executable = "nagi"`, the Python command; runs made with it are refused.

## Choosing the grid

- `nagi-sim nagi.toml --check` reads the input and prints the memory and how many cells the fastest value
  travels per step, without starting. Run it before submitting a new case.
- Memory is 8 bytes times the phase-space cells (space cells x velocity cells, summed over species), plus
  the ghost cells of the sweep. One core advances 1.2 to 1.5e8 cells per second; one step sweeps every
  space and velocity dimension once.
- Space: resolve the Debye length (dx <= 0.5 to 1 Debye length) and the scale of any surface layer.
- Velocity: dv <= about half the thermal speed of the coldest population, emitted particles included. The
  range must hold the distribution after acceleration through the largest potential drop.
- Time: `dt * omega_pe <= 0.2`. The free flight has no CFL limit, but a block of the space decomposition
  must be at least 3 + vmax*dt/dx cells wide.
- An oblique magnetic field needs `omega_c * dt <= 0.5`.

## Parameters

- Dotted keys address the input: `run.dt`, `species.0.maxwellian.0.density`, `body.0.potential`.
- `run.steps` and `run.end_time` exclude each other; giving one as a parameter drops the other of the case.
- An unknown key stops the run and is named in the error.
- `grid.ranks` must multiply to the number of MPI ranks. Leave it out unless the cut matters.

## Layout

- Space is divided over ranks, velocity is not. Use OpenMP inside a rank: 4 to 8 threads per rank is a good
  start, and 1 rank with many threads is as fast on one node.
- With every rank on one core, make sure ranks do not share cores. Ranks spin while they wait, and a run
  with shared cores is slower by a factor of 100 or more.

## Stopping and continuing

- Set `run.walltime` (seconds) somewhat below the job limit, or `output.checkpoint_every`. On reaching it
  the run writes a checkpoint and ends as `stopped`, which runops reports as failed because the end was
  not reached.
- `runo new --from RUN --continue` sets `run.resume_from` to the output of RUN. The checkpoint is read
  from there, so keep it until the new run has written its own. Steps and times count from the very start.
- Changing grids or species between the runs is refused.

## Checking a run

- `nagi info work/output` prints the state, the energies and the particles lost through the ends of the
  velocity grid. A loss above about 1e-6 of the number means the velocity range is too small.
- `history.csv`: total energy should be steady in a closed box; `l2_*` falling fast means the velocity
  grid is too coarse for the filaments that form.
- `nagi plot work/output` draws energies, surfaces, profiles and phase space.
- `from nagi import Run; r = Run("work/output")` reads everything (`r.field("phi")`, `r.surfaces[...]`).

## What it does not contain

Collisions, a self-consistent magnetic field, secondary electron emission, curved surfaces (bodies are
made of grid cells).
