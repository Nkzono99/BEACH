# BEACH Simulator Context

BEACH combines BEM-based surface charging with test-particle tracking. The simulation core is Fortran (`src/`, `app/`), while the Python package (`beach/`) provides configuration helpers, output loading, analysis, and visualization.

Core v1 behavior:

- Store charge on triangular boundary elements.
- Evaluate the electrostatic field from current element charges.
- Advance particles with a Boris pusher.
- Treat the first segment-triangle intersection as the collision.
- Absorb collided particles and deposit `charge_c * sampling.weight` onto the hit element.
- Commit charge deltas, statistics, and histories once per batch.
- The default surface model is insulator accumulation. Floating conductors per `mesh_id` (`surface_model="conductor"`), secondary electron emission on absorption, and photoemission are also implemented. Surface conduction or diffusion, dielectric polarization, and reflection or general collision models are not implemented (`references/SPEC.md`, section 2).

Configuration entry points:

- Usually edit `beach.toml` directly, and let the Fortran parser normalize high-level notation while loading.
- The Fortran runtime reads `beach.toml`.
- `beachx lint beach.toml` performs pre-run checks including TOML parsing, JSON Schema, high-level notation, and known constraints.
- The final key specification is `references/fortran_parameter_file.md`.

Primary outputs:

- `summary.txt`
- `charges.csv`
- `mesh_triangles.csv`
- `mesh_sources.csv`
- `charge_history.csv`
- `potential_history.csv`
- `mesh_potential.csv`
- `checkpoint_complete.txt`
- `macro_residuals.csv`
- `performance_profile.csv` when `BEACH_PROFILE=1`

Analysis entry points:

- CLI: `beachx inspect`, `beachx animate`, `beachx slices`, `beachx coulomb`, `beachx mobility`, `beachx kernel-forces`
- Python: `from beach import Beach`
- Fortran field kernel: run `make build-kernel`, then use `beachx kernel-forces`

Operational notes:

- `run.batch_count` is the number of batches of a fresh run; on resume it is the cumulative target.
- `particles.tracking.max_steps_per_particle` is the per-particle step limit.
- `output.diagnostics.charge_rel_change_threshold` is off by default (0); a positive value is an early-stop condition on `rel_change`.
- `[run.restart]` reads `summary.txt`, `charges.csv`, `checkpoint_complete.txt`, and the `macro_residuals.csv` / `charge_ledger.csv` it declares from `run.restart.from` (default: `output.dir`). The mesh must match the checkpoint. The MPI rank count may differ from the saved run.
- `fields.boundary = "periodic2"` handles two periodic axes and requires care with FMM and box boundary settings.
