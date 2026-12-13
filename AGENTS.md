# AGENTS.md

Always review in Japanese.

## Project overview
This repository provides **BEACH (BEM + Accumulated CHarge)**.

- Main simulation engine: **Fortran** (`src/`, `app/`, managed by fpm)
- Python layer: post-processing / visualization / workload utilities (`beach/`, `examples/`)

Core batch loop (current Fortran implementation):
1) compute E (and optional uniform B) from boundary-element charges
2) advance particles with Boris pusher
3) detect first collision against triangle elements
4) deposit charge to hit element (insulator accumulation)
5) commit charge deltas per batch and update stats/history

v1.0 focuses on insulator accumulation. Do not add abstractions for conductor/resistive
models until a current change actually implements them; preserve only minimal existing seams.

`SPEC.md` §2 is the current list of what is supported, implemented, and not implemented. The one
product configuration is the x/y-periodic irradiation cell; free-space direct/FMM with `volume_seed`
is a reference configuration that stays built and tested but gets no new features
(`docs/adr/0002-irradiation-cell-scope.md`).

## Repo layout
- `src/`, `app/`: Fortran runtime and physics core
- `tests/fortran`: Fortran unit/integration tests (fpm targets)
- `beach/`: Python package for reading/plotting Fortran outputs, layered `io` (readers, numpy only) <- `native` (ctypes field kernel) <- `analysis` <- `plot` (matplotlib); `facade.py` holds `Beach`, `config/` and `tooling/` (workload, close-pack, runops adapter) import without numpy, and `cli/` is `beachx`
- `tests/python`: Python tests, one subdirectory per layer (`io`, `analysis`, `native`, `facade`, `plot`, `config`, `cli`, `tooling`, `repo`, `workflow`); shared fixtures in `conftest.py`, `result_fixtures.py`, and `config_fixtures.py`
- `examples/`: runnable configs and helper scripts
- `docs/`, `SPEC.md`: behavior/spec documentation
- `plugins/beach-context/`: skills, references, and docs shipped to users (Codex plugin; in the wheel as `beach.agent_context`, which runops deploys into users' projects). Most `references/` files are byte-for-byte copies of canonical docs, examples, and the schema, checked by `tests/python/repo/test_documentation_contracts.py` and `make schema-check`; the copy list is in `.agents/skills/beach-documentation-writing/references/page-map.md`. A skill there names bundled files as `../../references/...` or `../../docs/...`, because runops rewrites exactly that prefix when it deploys.

## Setup
- Needs `make`, a Fortran compiler (`gfortran` etc.), and `fpm`.
- Development install: `python -m pip install -U pip setuptools wheel`, then `python -m pip install -e '.[dev]' --no-build-isolation`. The install also builds the release `beach` binary through `make install`.
- Build with fpm 0.12 or newer: check `fpm --version`, and set `FPM=<path>` in the environment of `make`, `build.sh`, or `pip install` when `PATH` (or a venv with the pip `fpm` wheel) has an older one; on KUDPC use `FPM=~/.local/bin/fpm`. fpm 0.10.1 adds `-standard-semantics` to the Intel release profile, and its `-assume ieee_compares` changed element potentials by up to 16 V and made a batch about 9 times slower (issue #136).

## How to run
- Installed binary: `beach examples/beach.toml`
- From the checkout: `make run CONFIG=examples/beach.toml` (release build through `build.sh`). Bare `make` is `make install`, which installs `beach` into `$PREFIX` (default `~/.local`).

Python CLI examples:
- `beachx inspect outputs/latest`
- `beachx animate outputs/latest --quantity charge --save outputs/latest/charge_history.gif`
- `beachx workload examples/beach.toml --threads 8`

## Tests / quality
`docs/developer/Workflow.md` has the table from changed area to tests and the gates outside the tiers; `Makefile` decides tier membership and `fpm.toml` names the Fortran test targets.

- Python tests: `pytest -q`
- Python lint: `make python-lint` (`ruff check .` plus `make python-format-check`; formatter and import sorting are rolled out per path, see `docs/developer/Workflow.md`, so use `make python-format` instead of `ruff format .`)
- Python type check: `make python-type-check` (strict summary and shared configuration modules)
- Fortran build check: `make check` (uses stable dev version metadata for incremental fpm builds)
- Tiered tests:
  - L0 static/build: `make test-l0` (`git diff --check`, source text check, `make python-lint`, `mypy`, `make schema-check`, `make check`)
  - L1 development loop: `make test` or `make test-l1` (ordinary Python tests + workflow smoke + quick Fortran targets)
  - L2 contract/integration: `make test-l2` (L1 + C ABI + free-space FMM accuracy targets + freshly built Python/native kernel + config/CLI contracts)
  - Full fpm suite: `make test-full` (every `fpm.toml` test target, including the opt-in far-correction ones)
- Validation workflow: `make test-validation-workflow` runs every periodic staging/provenance/analysis case; CI runs it separately from L2. `make test-python` keeps three workflow smoke cases; plain `pytest -q` collects the full suite.
- Python gates select tests by pytest marker, not by file. A test that needs the native kernel or the Fortran config checker takes the `field_kernel_library` or `native_checker` fixture, and `tests/python/conftest.py` marks it `native` or `config_native` so only `make test-python-native` / `make test-config-contract` run it. Mark tests that generate real periodic caches `field_kernel_cache` (`make test-field-kernel-cache`).
- Opt-in native cache/oracle gate: `make test-field-kernel-cache` (builds the shared kernel and runs cache reuse, shell/infinite comparisons, analytic plane oracles, and receipt tests; excluded from L1/L2 and `test-physics-release`)
- Periodic conductor relaxation: `test_surface_models_periodic` runs in `make test-fortran-far-correction`; free-space conductor tests stay in L1. Laplace derivative timings run only as a release benchmark.
- Per-target Fortran test: `FPM_ACTION=test ./build.sh --target <name>`. Build and test through `make` or `build.sh` rather than calling `fpm` directly: only `build.sh` resets the fpm cache after source files move and recompiles objects left stale by an interrupted build.
- Run one fpm build or test at a time, in the foreground or in the background. They share the same `build/` directory and conflict with each other.
- Fortran format: `fprettify -i 2` for `*.f90` / `*.F90`. Prefer `make fmt-fortran`, `make fmt-check-fortran`, and `pre-commit install`. `*.i90` files are automatically generated backups: ignore them and do not format them.
- `make test` は開発用 L1 とし、L1 の Fortran target は 1 本数秒に収める。free-space FMM の精度比較（`test_dynamics_fmm`, `test_dynamics_panel_fmm`, `test_coulomb_fmm_core_basic`, `test_coulomb_fmm_core_panel`）は L2 の `make test-fortran-contract` で実行する。`cached_kneq0` の cold build / exact Ewald correctness は `make test-fortran-far-correction`、速度比較は release profile の `make test-fortran-benchmark` で opt-in 実行する。`cached_kneq0` operator を作る長時間 test は far-correction へ、それ以外で数秒を超える test は L2 へ置き、L1 には足さない。

## Coding rules
- When writing or reviewing README files and documentation, follow `.agents/skills/beach-documentation-writing/SKILL.md`. Pages under `docs/` are Japanese only (`docs/adr/0003-documentation-restructure.md`); where a `.en.md` pair exists (`plugins/`, `docs/manuscript/README.md`), keep both behaviorally consistent.
- Do not change public APIs without updating docs + examples.
- When bumping versions or preparing a release, update both `pyproject.toml` and `fpm.toml` together to keep Python and Fortran package versions in sync.
- For core simulation behavior, treat Fortran implementation and docs (`SPEC.md`) as source of truth.
- Keep algorithms correctness-first; gate performance features behind flags.
- Add or update the smallest contract-level test needed when modifying field, collision,
  boundary, injection, or resume logic. Do not mirror implementation details in tests.
- Keep Python side lightweight; avoid heavy dependencies unless justified.

## Simplicity and compatibility
- Solve the present requirement with the smallest coherent change. Inspect existing code and
  dependencies before adding a helper, abstraction, configuration key, mode, fallback, or guard.
- Do not implement hypothetical future requirements. A new extension point must have a current
  caller or use case in the same change.
- Preserve backward compatibility for released public APIs and documented persistent formats.
  Do not add compatibility paths for unreleased features or internal implementation details;
  update all callers and tests instead.
- A compatibility alias, reader, or migration must name the public contract it protects and have
  a documented removal condition or support window. Do not silently keep two implementations.
- Before finishing, review the diff line by line and remove unused branches, duplicate checks,
  stale tests, and incidental refactors. Report every new user-facing parameter, hard runtime
  stop, compatibility path, and dependency with its present justification.

## Runtime validation
- Reserve hard runtime stops for invalid input detected at preflight, corrupt or unmappable
  persisted state, non-finite/overflowed state that cannot be committed meaningfully, and states
  for which the selected physical model is undefined.
- Finite nonconvergence, tolerance misses, rare-event rates, diagnostic inconsistencies, and
  provenance/fingerprint differences are warnings and output receipts unless continuing would
  make the physical state undefined. Preserve the finite state when it remains interpretable.
- Implementation invariants belong in focused tests. Do not add a production guard solely to
  catch a developer bug, and do not validate the same invariant at multiple runtime layers.
- Put input-combination checks in one preflight owner. Runtime code may rely on validated input
  instead of repeating configuration guards inside the batch loop.

## Test design
- Test public contracts, physical invariants, conservation laws, and reproduced bugs using an
  oracle independent of the implementation under test.
- Prefer real in-process collaborators over mocks when they are cheap. Do not assert private call
  sequences or preserve obsolete behavior only because an old test encodes it.
- Add one focused regression test at the lowest meaningful layer. Add an integration test only
  when the failure crosses component boundaries, and remove tests together with removed behavior.

## Simulator invariants (v1.0)
- Interaction: absorption only (default).
- Surface model: insulator accumulation only.
- Batch execution: run for configured `sim.batch_count` batches, or stop earlier at the first accepted batch whose
  `rel_change` falls below a positive `output.diagnostics.charge_rel_change_threshold` (`sim.tol_rel`; 0 disables).
- Per-particle advance limit: `sim.max_step`.
