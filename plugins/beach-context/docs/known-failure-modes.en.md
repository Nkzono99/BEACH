# BEACH Known Failure Modes

## Install/Build

- Missing Fortran compiler or `fpm`: `pip install beach-bem` builds the Fortran binary and needs build tools.
- `make` profile mismatch: pip builds use `INSTALL_PROFILE=auto` and may fall back to `generic` unless `BEACH_PIP_FALLBACK_GENERIC=0`.
- OpenMP flags differ by compiler/environment. Prefer repository `make` targets in a development checkout.

## Config Parsing

- Unknown sections or keys are errors in the Fortran TOML parser.
- `"$schema"` before the first section is not accepted by the Fortran parser; use `#:schema ...` comments.
- `run.batch.duration_s` and `run.batch.duration_steps` are mutually exclusive.
- `inflow` and `photo_raycast` require resolved `run.batch.duration_s > 0`.
- `distribution.temperature_k` and `distribution.temperature_ev` are mutually exclusive.
- `fields.external.electric_v_m` and the `fields.external.electric_magnitude_v_m` angle form are mutually exclusive.
- `fields.boundary = "periodic2"` requires a consistent two-axis periodic box boundary setup and is designed for FMM mode.

## Runtime/Output

- A positive `output.diagnostics.charge_rel_change_threshold` stops the run before `run.batch_count`; check `charge_rel_change_threshold_reached` before treating a short run as failed.
- Frequent history output, `output.history.potential`, large meshes, and many batches can create large CSV outputs.
- `[run.restart]` needs `summary.txt`, `charges.csv`, `checkpoint_complete.txt`, and the `macro_residuals.csv` / `charge_ledger.csv` that the checkpoint declares, in `run.restart.from` or else `output.dir`. A missing required file stops the run instead of starting a new one.
- Resume stops when the mesh differs from the checkpoint. The MPI rank count may differ from the saved run. RNG state files (`rng_state*.txt`) are checked only for checkpoints written before schema v11.
- A first `cached_kneq0` run that prints no batch line for a long time is building the far-correction operator or waiting on the cache lock (`operator-<fingerprint>.bin.lock`). Check `periodic2_cache_hit` / `periodic2_operator_build_count` in `summary.txt`, and run `beach --prepare-periodic-cache` in a separate job beforehand.
- Missing `charge_history.csv` usually means `output.history.stride_batches <= 0`.
- Missing `mesh_potential.csv` usually means `output.final.mesh_potential = false`.

## Physics/Numerics

- Growing `survived_max_step` can indicate particles do not hit or escape within `particles.tracking.max_steps_per_particle`.
- Unexpectedly low absorption can come from injection face direction, box boundary, mesh placement, or drift velocity sign.
- Strong field spikes can come from under-resolved panel geometry, sampling very near a charged edge or vertex, or excessive accumulated charge.
- Python field and potential post-processing uses the native P0 panel kernel; make sure the shared field-kernel library and run configuration match the output.
