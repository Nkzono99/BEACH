# BEACH simulator context

BEACH は BEM による表面帯電とテスト粒子追跡を組み合わせた simulator です。計算本体は Fortran (`src/`, `app/`) で、Python package (`beach/`) は設定補助、出力読み込み、解析、可視化を担当します。

現行 v1 系の中心仕様:

- 三角形境界要素に電荷を保持する。
- 現在の要素電荷から静電場を評価する。
- 粒子は Boris pusher で前進する。
- 線分と三角形の最初の交差を衝突として扱う。
- 衝突粒子は吸収され、`charge_c * sampling.weight` が hit element に堆積する。
- batch ごとに電荷差分、統計、履歴を commit する。
- surface model は insulator accumulation が既定。`mesh_id` ごとの浮遊 conductor（`surface_model="conductor"`）、吸収時の二次電子放出、光電子放出も実装済み。表面導電・拡散、誘電体分極、反射を含む一般化衝突モデルは未実装（`references/SPEC.md` の 2 節）。

設定入口:

- 普段は `beach.toml` を直接編集し、必要に応じて Fortran parser が高水準記法を読み込み時に正規化する。
- Fortran 実行系が直接読むのは `beach.toml`。
- `beachx lint beach.toml` は TOML parse、JSON Schema、高水準記法、既知制約を含む事前検査。
- 最終キー仕様は `references/fortran_parameter_file.md`。

主要な出力:

- `summary.txt`
- `charges.csv`
- `mesh_triangles.csv`
- `mesh_sources.csv`
- `charge_history.csv`
- `potential_history.csv`
- `mesh_potential.csv`
- `checkpoint_complete.txt`
- `macro_residuals.csv`
- `performance_profile.csv` (`BEACH_PROFILE=1`)

解析入口:

- CLI: `beachx inspect`, `beachx animate`, `beachx slices`, `beachx coulomb`, `beachx mobility`, `beachx kernel-forces`
- Python: `from beach import Beach`
- Fortran field kernel: `make build-kernel` 後に `beachx kernel-forces`

実行上の注意:

- `run.batch_count` は通常実行の batch 数。再開時は累積の到達数。
- `particles.tracking.max_steps_per_particle` は粒子ごとの上限 step。
- `output.diagnostics.charge_rel_change_threshold` は既定 0 で無効。正の値は `rel_change` に対する早期終了条件。
- `[run.restart]` では `run.restart.from`（未指定なら `output.dir`）の `summary.txt`, `charges.csv`, `checkpoint_complete.txt` と、それが宣言する `macro_residuals.csv`・`charge_ledger.csv` を使う。mesh は checkpoint と一致している必要がある。MPI の rank 数は保存時と違ってよい。
- `fields.boundary = "periodic2"` は 2 軸周期境界を扱い、FMM と box boundary 設定の組み合わせに注意する。
