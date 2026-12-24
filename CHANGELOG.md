# Changelog

## 0.1.0 (unreleased)

First version.

- Vlasov-Poisson in 1-3 space and 1-3 velocity dimensions, any number of species, uniform magnetic field.
- Conservative semi-Lagrangian advection, fifth order in space, with monotonicity and positivity limits.
- Periodic, reservoir, absorbing and reflecting ends; potential, field and floating conditions.
- Insulating bodies that keep charge where it lands, driven and floating conductors, lit emission with shadows.
- Spheres and cylinders emit as the smooth surface, not as the steps of the grid, and as insulators share the charge
  that lands on neighbouring steps.
- Conjugate gradients with a multigrid preconditioner for the field in two and three dimensions.
- Advection kernels written with AVX-512 instructions, and in Fortran for other CPUs.
- MPI over space and OpenMP inside a rank, which works on the lines that have arrived while others travel;
  checkpoints that restart on another number of ranks.
- Ranks and threads share the cells outside the bodies, and only those cells hold a distribution.
- One rank per node writes and reads its part of a checkpoint.
- Tables, fields and phase-space output are written by a background thread, so ranks do not wait for the file system.
- `.npy` and CSV output, the `nagi` Python package (reader, plots, templates) and a runops adapter.
