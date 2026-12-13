---
name: beach-run-diagnose
description: Diagnose failed BEACH installs, builds, runs, abnormal termination, missing outputs, restart failures, config parser errors, and suspicious simulation statistics. Use when the user provides a failed command, build log, runtime log, output directory listing, Slurm result, stack trace, or abnormal BEACH result (「BEACH の実行が落ちた」「出力が無い」「再開できない」「結果がおかしい」).
---

## Response Language

- Respond in the user's language. If the request mixes languages and includes Japanese, use Japanese.
- Keep code identifiers, TOML keys, file paths, commands, log excerpts, and module names unchanged.
- If language is unclear, default to Japanese.

## Context Sources

Prefer:

- User command, log, config file, output listing, recent parameter changes, and installed version.
- Bundled references: `../../references/SPEC.md`, `../../references/README.md`, `../../references/fortran_parameter_file.md`, `../../references/config_workflow.md`, `../../references/fortran_workflow.md`, `../../references/python_postprocess_api.md`.
- Bundled docs: `../../docs/known-failure-modes.md`, `../../docs/usage-workflows.md`, `../../docs/simulator-context.md`.
- Repo root docs/source only when the full checkout is available and may be newer.

## Diagnosis Flow

1. Classify the failure phase:
   - install/package build
   - Fortran/fpm compile or link
   - config lint (`beachx lint`: schema, then Fortran preflight)
   - config parsing in Fortran runtime
   - initialization
   - main-loop physics/numerics
   - output writing or Python post-processing
   - resume/continuation
2. Extract the first meaningful error. Later MPI/fpm/Python errors are often downstream.
3. Map symptoms to BEACH facts:
   - `beachx lint beach.toml` checks the TOML, the JSON Schema, and then the Fortran preflight (`beach --check-config`). It fails when it cannot find the `beach` executable (`--beach`, `BEACH_CONFIG_CHECK_EXE`, then `PATH`).
   - The Fortran runtime reads `beach.toml`.
   - Unknown TOML tables/keys are parser errors (`Unknown key in [...]`, `Unknown or mixed-layout table/key`).
   - A positive `output.diagnostics.charge_rel_change_threshold` ends the run early (`charge_rel_change_threshold_reached=T`); fewer `batches` than `run.batch_count` is then expected.
   - `output.history.stride_batches <= 0` means no `charge_history.csv`.
   - A periodic2 `cached_kneq0` run that stalls before the first batch line is building the far-correction operator or waiting on `operator-<fingerprint>.bin.lock`; confirm with `periodic2_cache_hit` / `periodic2_operator_build_count` and recommend a separate `beach --prepare-periodic-cache` job with more ranks and a shared `BEACH_CACHE_DIR`.
   - `output.final.mesh_potential = false` means no `mesh_potential.csv`.
   - Resume needs `summary.txt`, `charges.csv`, `checkpoint_complete.txt`, and the `macro_residuals.csv` / `charge_ledger.csv` that the checkpoint declares, read from `run.restart.from` or else `output.dir`. The mesh must match the checkpoint; the MPI rank count may differ. RNG state files (`rng_state*.txt`) are checked only for checkpoints written before schema v11.
4. Propose the smallest confirmation command.
5. If code changes are needed, scope them to the failing phase and avoid unrelated interfaces.

## Common Symptom Map

- Missing compiler or `fpm`: install/build prerequisite problem.
- `pip install beach-bem` build failure: Fortran toolchain, `make install`, or `INSTALL_PROFILE` issue.
- `Unknown key in [...]` / `Unknown or mixed-layout table`: `beach.toml` key or table mismatch with the Fortran parser.
- `run.batch.duration_s` errors: mutually exclusive or missing resolved positive duration for `inflow` / `photo_raycast`.
- Empty or tiny absorption: injection direction, injection region, mesh placement, boundary condition, or `particles.tracking.max_steps_per_particle`.
- Large `survived_max_step`: particles remain alive until `particles.tracking.max_steps_per_particle`.
- Missing output file: output flag/cadence, early termination, wrong `output.dir`, or looking at stale directory.
- Resume failure: missing or incomplete checkpoint files, or a mesh that differs from the checkpoint. A missing required file stops the run; it does not fall back to a new run.
- Python analysis mismatch: field and potential analysis recomputes with the native P0 panel kernel; check that the shared kernel library, the `beach.toml` near the output, and its periodic2/FMM settings match the run.

## Output

Use the response language and translate headings when appropriate:

```text
## 実行診断

### フェーズ
...

### 根本原因候補
...

### 確認した根拠
...

### 最小の対処
1. ...

### 追加で必要な情報
- ...
```

When a command was requested, include the important output lines in the answer because the user may not see tool output directly.
