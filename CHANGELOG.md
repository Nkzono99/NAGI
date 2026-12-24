# Changelog

## 0.1.0 (unreleased)

First version.

- Vlasov-Poisson in 1-3 space and 1-3 velocity dimensions, any number of species, uniform magnetic field.
- Conservative semi-Lagrangian advection, fifth order in space, with monotonicity and positivity limits.
- Periodic, reservoir, absorbing and reflecting ends; potential, field and floating conditions.
- Insulating bodies that keep charge where it lands, driven and floating conductors, lit emission with shadows.
- Emission from spheres and cylinders follows the smooth surface, not the steps of the grid.
- MPI over space and OpenMP inside a rank; checkpoints that restart on another number of ranks.
- `.npy` and CSV output, the `nagi` Python package (reader, plots, templates) and a runops adapter.
