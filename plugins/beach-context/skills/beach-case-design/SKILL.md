---
name: beach-case-design
description: Design BEACH simulation configs, parameter edits, and sweeps from physical intent while mapping choices to beach.toml, mesh, species, solver, output, and workload controls. Use when the user asks which parameter controls a phenomenon, how to build a new BEACH setup, or how to plan a parameter sweep (「BEACH のどのパラメータを変えればよいか」「新しいケースを作りたい」「パラメータスイープを組みたい」).
---

## Response Language

- Respond in the user's language. If the request mixes languages and includes Japanese, use Japanese.
- Keep code identifiers, TOML keys, commands, and file paths unchanged.
- If language is unclear, default to Japanese.

## Source Order

1. User's scientific objective, existing config, constraints, and target output.
2. Bundled references: `../../references/config_workflow.md`, `../../references/fortran_parameter_file.md`, `../../references/SPEC.md`, `../../references/examples/periodic2_basic.toml`, `../../references/examples/beach.toml`.
3. Bundled docs: `../../docs/simulator-context.md`, `../../docs/usage-workflows.md`, `../../docs/known-failure-modes.md`.
4. Repo docs/source only when the full checkout is available and may be newer.

## Design Workflow

- Design a direct `beach.toml`. Use high-level notation only when it makes geometry or injection intent clearer.
- Identify the physical objective: reservoir plasma, photoelectron emission, object charging, periodic slab, mobility, force/torque, or workload test.
- Separate physical controls from numerical controls:
  - physical: species charge/mass, density, temperature, drift velocity, injection face, external `fields.external.electric_v_m`/`fields.external.magnetic_t`, mesh/object geometry, photo current.
  - numerical: `particles.tracking.dt_s`, `run.batch.duration_s`, `run.batch_count`, `particles.tracking.max_steps_per_particle`, macro-particle target, solver mode, tree/FMM controls, history cadence.
- Treat the P0 triangle panel as the fixed element source.
- Preserve comparable diagnostics across sweep cases: output flags, history cadence, seed policy, mesh resolution, and solver settings.
- For sweeps, vary one primary physical control at a time unless the user explicitly asks for coupled scaling.
- Estimate cost risk before proposing large batch/mesh/history settings.
- For `fields.periodic.backend="cached_kneq0"`, plan the far-correction cache as its own step: a short job with more MPI ranks than production runs `beach --prepare-periodic-cache beach.toml` for every distinct box/order/Ewald setting and every object set of a sweep (sequentially in one job), with `BEACH_CACHE_DIR` on a shared file system; production jobs depend on it (`--dependency=afterok`) and should report `periodic2_cache_hit=T`. Do not let many production jobs cold-build the same cache: they serialize on its lock.
- Take the model scope from `../../references/SPEC.md` §2. Implemented: insulator accumulation (the default), floating conductors per `mesh_id` (`surface_model="conductor"`), absorption with optional secondary electron emission, and photoemission. Not implemented: surface conduction or diffusion, dielectric polarization, and reflection or general collision models. The supported product configuration is the x/y-periodic irradiation cell; free-space direct/FMM with `volume_seed` is a reference configuration, and other combinations are rejected by `beachx lint` and the Fortran preflight.
- Treat `sheath.closure="zero_current"` (Zhao model) and `"fixed_reservoir"` (fixed incident-distribution model)
  as the implemented reduced outer-sheath closures: the zero-current root of the outer 1-D sheath sets species
  currents and z-high barriers, and `outflow_refresh_batches>0` re-solves the root from the observed PE and SEE
  outflow (a quasi-static weak coupling for periodic regolith cells).
- Keep full-VDF, 1D PIC, time-dependent outer-sheath solvers, and external particle
  transport outside the BEACH runtime scope. The removed matching-plane coupling is not available.
- Use local reservoir inflow, scalar barriers, or closed PE as alternative boundary
  models when they fit the physical intent; do not stack them on the Zhao closure.

## Output

For explanations:

```text
## パラメータ説明
- 対象:
- 関連セクション:
- 意味:
- 関連する制約:
- 参照:
```

For setup or sweep design:

```text
## 設計案

### 固定する条件
- ...

### 変更するパラメータ
- ...

### sweep 表
| case | parameter | value | reason |
| --- | --- | --- | --- |

### 実行前チェック
- ...
```

Use TOML snippets only for the fields that matter. Do not generate a huge full config unless the user asks for one.
