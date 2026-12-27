title: 出力形式リファレンス

# 出力形式リファレンス

BEACH の出力について、**どのファイルが生成されるか、どの列・receipt を読めばよいか、再開に何が必要か**を
調べるためのリファレンスです。receipt は、入力値そのものではなく、実行時に解決された設定や状態を
`summary.txt` に `key=value` 形式で残した記録です。

初めて結果を確認する場合は、先に[出力ファイルを調べる](../guide/OutputGuide.md)の手順を実行してください。
ファイル生成条件の機械可読な正本は `schemas/beach.output-manifest.json` です。

## ファイル生成条件

各行に、そのファイルの生成条件、形式、用途、reader または再開での役割をまとめています。複雑なファイルは
リンク先で同じ情報を再掲してから、列や判定規則を展開します。

| ファイル | 生成条件 | 形式と用途 | Python reader / 再開 |
| --- | --- | --- | --- |
| `summary.txt` | `output.enabled=true` | `key=value` receipt。[完了判定と主要 key](#構成固有の値を探す) | `RunResult` の各属性。再開に必須 |
| `charges.csv` | `output.enabled=true` | `elem_idx`, `charge_C`。要素ごとの最終 signed charge | `result.charges`。再開に必須 |
| `mesh_triangles.csv` | `output.enabled=true` | `elem_idx`, `v0x`, `v0y`, `v0z`, `v1x`, `v1y`, `v1z`, `v2x`, `v2y`, `v2z`, `charge_C`, `mesh_id` | `result.mesh.triangles`, `result.mesh.mesh_ids`。再開には不使用 |
| `mesh_sources.csv` | OBJ または template mesh で `output.enabled=true` | `mesh_id`, `source_kind`, `template_kind`, `surface_model`, `epsilon_r`, `elem_count` | `result.mesh.mesh_sources`。再開には不使用 |
| `mesh_potential.csv` | `output.enabled=true` かつ `output.final.mesh_potential=true` | `elem_idx`, `potential_V`。[電位の構成](#mesh-電位) | `result.mesh.mesh_potential_v`。再開には不使用 |
| `charge_history.csv` / `charge_history.bin` | `output.enabled=true` かつ `output.history.stride_batches>0` | [要素別の電荷とバッチ統計](#履歴) | `result.history.charge`。再開には不使用 |
| `potential_history.csv` / `potential_history.bin` | `output.enabled=true`、`output.history.potential=true`、`output.history.stride_batches>0` | [要素重心の電位](#履歴) | `result.history.potential`。再開には不使用 |
| `top_reference_history.csv` | `output.enabled=true`、`output.history.potential=true`、`output.history.stride_batches>0`、`[domain]` の box あり | `batch`, `simulated_time_s`, `z_high_m`, `sample_n`, `potential_mean_V`, `potential_std_V`, `potential_min_V`, `potential_max_V`, `switch_phi_rms_mismatch_V`, `switch_Ez_rms_mismatch_V_m` | `result.top_reference_history`。再開には不使用 |
| `matching_plane_history.csv` | `output.enabled=true`、`output.history.stride_batches>0`、[`outflow_refresh_batches>0` の外部シース（`zero_current` / `fixed_reservoir`）](#zhao_stationary) | [21 列の外部状態](#zhao_stationary) | `result.matching_plane_history`。再開には不使用 |
| `matching_plane_spectrum_history.csv` | `matching_plane_history.csv` と同じ | [外部源スペクトル](#zhao_stationary)の正の bin ごとに `batch`, `simulated_time_s`, `bin`, `energy_low_eV`, `energy_high_eV`, `photoelectron_outward_flux_m2_s` | `result.matching_plane_spectrum_history`。再開には不使用 |
| `fixed_current_history.csv` | `output.enabled=true`、`output.history.stride_batches>0`、外部シース（`zero_current` / `fixed_reservoir`）または `charging.closure="fixed_current"` の species あり | [species・channel ごとの追跡電荷と目標電荷](#固定電流の倍率) | `result.fixed_current_history`。再開には不使用 |
| `secondary_emission_history.csv` | 出力有効、SEE 有効な入射種あり。受理バッチごと | `batch,incident_species,hits,emitted_count,emitted_charge_c,mean_yield,generation_capped_count` | `result.secondary_emission_history`。再開には不使用 |
| `charge_ledger.csv` | `output.enabled=true` かつ charge ledger state あり | [species ごとの 25 列](#charge-ledger) | `result.ledger`。summary に ledger metadata があれば再開に必須 |
| `macro_residuals.csv` | `output.enabled=true` かつ macro 粒子数の残差 state あり | `species_idx`, `face`, `residual` | `RunResult` 属性なし。schema v8 以降は manifest 宣言時に再開に必須 |
| `checkpoint_complete.txt` | `output.enabled=true`。final output と各 periodic slot | `key=value` 完了 manifest。[意味と選択規則](#再開に使うファイル) | `RunResult` 属性なし。schema v8 以降は再開に必須 |
| `checkpoint_latest.txt` | `output.enabled=true` かつ `output.checkpoint.stride_batches>0` で該当 accepted batch の commit 後 | periodic slot の案内 | reader の候補選択 hint であり、完全性の証拠ではない |
| `performance_profile.csv` | `BEACH_PROFILE=1` かつ `output.enabled=true` | コメント行後に `region`, `calls_sum`, `calls_mean`, `rank_min_s`, `rank_mean_s`, `rank_max_s`, `imbalance_ratio` | `result.performance_profile`、`load_performance_profile`、`beachx profile <output_dir>`。再開には不使用 |

Python reader の必須入力は `summary.txt` と `charges.csv` です。他のファイルは設定または runtime state に
応じて省略されます。

## 構成固有の値を探す

`summary.txt` は `output.enabled=true` で生成される `key=value` ファイルです。

`load_run(...)` は主要値を `RunResult` の属性へ変換し、型付きでない receipt は
`beach.io.summary.load_summary_file(...)` から読めます。

### 完了判定

実行完了と checkpoint の完全性は別の条件です。

| 確認対象 | 条件 | この条件が保証しないこと |
| --- | --- | --- |
| 要求した batch の完了 | `summary.txt` の `batches == run.batch_count` | 数値収束や物理的妥当性 |
| schema v8 以降の checkpoint 完全性 | `checkpoint_complete.txt` が `state=complete` で、manifest と必須ファイルが整合する | `run.batch_count` までの実行完了 |
| Python reader での読込成功 | `summary.txt` と `charges.csv` が reader 契約を満たす | checkpoint 完全性や物理的妥当性 |

`checkpoint_complete.txt` は書き込み transaction の完了を示す manifest です。途中の periodic checkpoint も
`state=complete` になり得るため、実行目標の到達判定には使いません。数値・物理的な受理条件は
[計算結果の妥当性確認](../guide/ValidationGuide.md)を参照してください。現行 schema の正常終了出力として扱うには、
表の最初の 2 条件を両方確認します。

### `summary.txt` の共通 receipt

以下は結果の読解と再開判断に使う主要 receipt です。`summary.txt` のすべての内部診断 key を固定 API として
列挙する節ではありません。全 producer は [`bem_output_writer.f90`](../../src/runtime/bem_output_writer.f90)、
Python が型付き属性へ変換する scalar key は [`summary.py`](../../beach/io/summary.py) の `SUMMARY_FIELDS` を正本とします。

| receipt | 内容 |
| --- | --- |
| `mesh_nelem`, `mesh_count`, `mpi_world_size` | mesh と MPI 構成 |
| `batches`, `processed_particles`, `absorbed`, `escaped`, `escaped_boundary`, `survived_max_step` | 実行量と主要な粒子 outcome |
| `simulated_time_s`, `last_rel_change` | 受理済みの模擬時間と最終相対変化 |
| `charge_rel_change_threshold`, `charge_rel_change_threshold_reached` | 解決済みの相対変化閾値（0 は無効）と、`last_rel_change` がそれを下回って run を終えたか |
| `checkpoint_schema_version`, `checkpoint_stride` | checkpoint の形式世代と解決済み出力間隔 |
| `mesh_fingerprint` | 保存電荷を要素へ対応付けるための ordered mesh 識別子 |
| `reservoir_inflow_map` | 解決済み reservoir 流入モデル |

build receipt は次の 5 key です。

| receipt | 内容 |
| --- | --- |
| `build_info_schema_version` | build receipt の schema |
| `build_version` | BEACH version |
| `build_version_mode` | version の解決方法 |
| `build_source_commit` | source commit |
| `build_id` | build 識別子 |

複数回の box 境界 event は次の 5 key で診断します。

| receipt | 内容 |
| --- | --- |
| `multiple_box_events_retry_attempted` | retry を試した粒子数 |
| `multiple_box_events_retry_resolved` | retry で解決した粒子数 |
| `adaptive_substep_halved_steps` | 適応サブステップで半分にした `dt_s` step の数（`substep_field_change_max > 0` のとき） |
| `adaptive_substeps` | 半分にした step の中で受理した sub-step の総数 |
| `adaptive_substep_depth_limited_steps` | 半分化が `substep_max_halvings` の上限に達した step の数。多いときは上限か `dt_s` を見直す |
| `adaptive_grown_steps` | `particles.tracking.step_growth` で `dt_s` より長く進めた push の数 |
| `adaptive_step_growth_max` | `step_growth` の 2 倍化回数の上限（無効なら 0） |
| `multiple_box_events_soft_discarded` | soft-discard した粒子数 |
| `multiple_box_events_soft_discard_fraction` | `processed_particles` に対する soft-discard の割合 |
| `multiple_box_events_soft_discarded_abs_charge_C` | soft-discard した絶対電荷の総量 [C] |

### Python が型付きで読む scalar

この表は `beach.io.summary.SUMMARY_FIELDS` から生成します。
`PYTHONPATH=. python tools/generate_summary_reference.py` で更新し、`--check` で同期を確認します。

<!-- BEGIN GENERATED SUMMARY FIELDS -->

| summary.txt key | RunResult attribute | Type | Required / default |
|---|---|---|---|
| `mesh_nelem` | `summary.mesh_nelem` | `nonnegative_int` | required |
| `processed_particles` | `summary.processed_particles` | `nonnegative_int` | required |
| `absorbed` | `summary.absorbed` | `nonnegative_int` | required |
| `escaped` | `summary.escaped` | `nonnegative_int` | required |
| `batches` | `summary.batches` | `nonnegative_int` | required |
| `last_rel_change` | `summary.last_rel_change` | `nonnegative_float` | required |
| `escaped_boundary` | `summary.escaped_boundary` | `nonnegative_int` | `0` |
| `survived_max_step` | `summary.survived_max_step` | `nonnegative_int` | `0` |
| `simulated_time_s` | `summary.simulated_time_s` | `nonnegative_float` | `None` |
| `checkpoint_schema_version` | `receipts.checkpoint_schema_version` | `nonnegative_int` | `None` |
| `model_fingerprint` | `receipts.model_fingerprint` | `str` | `None` |
| `mesh_fingerprint` | `receipts.mesh_fingerprint` | `str` | `None` |
| `species_fingerprint` | `receipts.species_fingerprint` | `str` | `None` |
| `field_source_model` | `field.source_model` | `model` | `'unknown'` |
| `field_kernel_id` | `field.kernel_id` | `str` | `None` |
| `charge_ledger_residual_C` | `diagnostics.charge_ledger_residual_c` | `float` | `None` |
| `periodic2_cache_hit` | `diagnostics.periodic2_cache_hit` | `bool` | `None` |
| `periodic2_operator_build_count` | `diagnostics.periodic2_operator_build_count` | `nonnegative_int` | `None` |
| `periodic2_cache_fingerprint` | `diagnostics.periodic2_cache_fingerprint` | `str` | `None` |
| `periodic2_cache_path` | `diagnostics.periodic2_cache_path` | `str` | `None` |
| `periodic2_generation_tolerance` | `diagnostics.periodic2_generation_tolerance` | `float` | `None` |
| `multiple_box_events_retry_attempted` | `diagnostics.multiple_box_events_retry_attempted` | `nonnegative_int` | `0` |
| `multiple_box_events_retry_resolved` | `diagnostics.multiple_box_events_retry_resolved` | `nonnegative_int` | `0` |
| `multiple_box_events_soft_discarded` | `diagnostics.multiple_box_events_soft_discarded` | `nonnegative_int` | `0` |
| `multiple_box_events_soft_discarded_abs_charge_C` | `diagnostics.multiple_box_events_soft_discarded_abs_charge_c` | `nonnegative_float` | `0.0` |
| `multiple_box_events_soft_discard_fraction` | `diagnostics.multiple_box_events_soft_discard_fraction` | `nonnegative_float` | `0.0` |
| `adaptive_nonzero_mode_rejected_trials` | `diagnostics.adaptive_nonzero_mode_rejected_trials` | `nonnegative_int` | `0` |
| `adaptive_nonzero_mode_last_batch_duration_s` | `diagnostics.adaptive_nonzero_mode_last_batch_duration_s` | `nonnegative_float` | `None` |
| `adaptive_nonzero_mode_last_potential_step_V` | `diagnostics.adaptive_nonzero_mode_last_potential_step_v` | `nonnegative_float` | `None` |
| `adaptive_nonzero_mode_omp_threads` | `diagnostics.adaptive_nonzero_mode_omp_threads` | `nonnegative_int` | `None` |
| `periodic2_max_nonzero_mode_potential_step_V` | `diagnostics.periodic2_max_nonzero_mode_potential_step_v` | `nonnegative_float` | `None` |

<!-- END GENERATED SUMMARY FIELDS -->

### 場と境界の receipt

field-reconstruction schema v2 は、Python で実行時と同じ電場を再構成するための receipt です。新しい出力では、
近くに置かれた `beach.toml` から推測せず、`result.receipts.field_reconstruction` を使います。

| receipt | 内容 |
| --- | --- |
| `field_reconstruction_schema_version` | field-reconstruction receipt の schema。現行値は 2 |
| `field_reconstruction_resolved_field_solver` | 実際に選ばれた `direct` / `treecode` / `fmm` |
| `field_reconstruction_fmm_expansion_order` | FMM 展開次数。schema v2 では上の key とともに必須 |
| `field_reconstruction_field_bc_mode` | 解決済みの `free` / `periodic2` |
| `field_reconstruction_e0_V_m` | 解決済みの一様外部電場 `E0`。`[[export.inputs]]` で受け取る run では、最後の batch で使った値 |
| `field_reconstruction_use_box`, `field_reconstruction_box_min_m`, `field_reconstruction_box_max_m` | box の有無と範囲 |
| `field_reconstruction_boundary_low`, `field_reconstruction_boundary_high` | 6 面の解決済み境界 |
| `field_reconstruction_tree_theta`, `field_reconstruction_tree_leaf_max` | 実行時に使った tree 設定 |

periodic field の key は次のとおりです。物理的な意味と solver の選択は
[periodic2 の電場モデル](../models/PeriodicElectrostatics.md)を参照してください。

| receipt | 内容 |
| --- | --- |
| `field_reconstruction_upper_fourier_switch_active` | 上部 Fourier 切替の有無。古い v2 receipt にない場合は false |
| `field_reconstruction_upper_fourier_switch_height_m`, `field_reconstruction_upper_fourier_switch_mode_layers` | 選択済みの切替高さと次数。古い v2 receipt では0 |
| `field_reconstruction_periodic_image_layers` | 近傍 image shell 数 |
| `field_reconstruction_periodic_far_correction` | far-correction model |
| `field_reconstruction_periodic_nonzero_mode_backend` | 非零 mode backend |
| `field_reconstruction_periodic_zero_mode_policy` | zero-mode policy |
| `field_reconstruction_periodic_lower_boundary_model` | lower-boundary model |
| `field_reconstruction_periodic_reference_mode_layers` | reference 非零 mode の image layers |
| `field_reconstruction_periodic_panel_quadrature_order` | panel quadrature order |
| `field_reconstruction_periodic_ewald_alpha` | Ewald splitting parameter |
| `field_reconstruction_periodic_ewald_layers` | Ewald layer 数 |
| `field_reconstruction_periodic_cache_dir` | operator cache directory |
| `field_reconstruction_periodic_generation_tolerance` | operator 生成 tolerance |

`upper_fourier_switch_active`、`upper_fourier_switch_height_m`、`upper_fourier_switch_mode_layers` は snapshot の切替状態です。
`upper_fourier_switch_selected_mismatch_V` は、auto / 固定高さで同じ代理電荷3組の最大 rms 電位差です。
`top_reference_history.csv` の `switch_phi_rms_mismatch_V` と `switch_Ez_rms_mismatch_V_m` は、history stride ごとに実電荷で測る
切替面12×12点の FMM−Fourier 差の rms で、off 時は0です。切替が有効な run の H 近傍は Fourier 評価であり、Python の `FieldKernel` は再現しません。
`periodic2_lower_boundary_field_V_m` は実際の零モード下端場です。

### `zhao_stationary`

`[sheath]` で選ぶ物理モデル、Type A/B/C、適用限界は
[Zhao stationary closure](../models/ZhaoStationaryClosure.md)と[固定入射モデル](../models/FixedReservoirClosure.md)を参照してください。
この節は receipt の読み方だけを定義します。固定入射モデル（`fixed_reservoir`）も同じ receipt を書き、違いは各行に記します。

| receipt | 読み方 |
| --- | --- |
| `surface_current_model`, `surface_current_model_zhao_branch` | 選択された model と初期根の branch（Zhao モデル） |
| `surface_current_model_fixed_reservoir_closure`, `surface_current_model_fixed_reservoir_branch` | `sheath.closure="fixed_reservoir"` の閉じ方（固定入射モデルの `finite_column`・`presheath`、横流れモデルの `crossflow`・`crossflow_linear`）と初期根の枝（`zhao_branch` の代わりに書く） |
| `surface_current_model_replaced_return_flux_m2_s` | 固定入射モデルの `B_out`・`B_nw` で、外部モデルが置き換えて上端面から戻す電子の数流束（初期根）。他の枝は 0 |
| `surface_current_model_outflow_refresh_batches` | 外部根を解き直す accepted batch 間隔。0 は初期根を固定 |
| `surface_current_model_dynamic_state_source` | `initial_root` なら下表が run 中の値。`matching_plane_state_outflow_refresh` なら現在の外部状態は `matching_plane_*` |
| `surface_current_model_outer_return_position` | 外部障壁で戻る粒子の位置。`cell_uniform` は z-high 面内一様、`crossing_point` は横切り位置 |
| `surface_current_model_kinetic_contract` | 電流と対になる速度空間境界写像の契約。Zhao モデルは `zhao_barrier_v1`、固定入射モデルは置き換えて戻す電子を含む `fixed_reservoir_barrier_v1`、横流れモデルは上流電子を端の分布の表から入れる `crossflow_edge_table_v1` |
| `surface_current_model_photoelectron_active` | PE channel の有無。false なら PE 関連 receipt は 0 |
| `surface_current_model_reference_area_m2` | 電流 target の参照面積 |
| `surface_current_model_phi0_V`, `surface_current_model_phi_m_V` | 解かれた表面電位と極小電位。横流れモデルの `phi_m_V` は上端面と内層の端の間の最低電位（`A` は谷、`B` は端で 0 V より高い、`C` は上端面） |
| `surface_current_model_upstream_negative_band_V` | 上流に接する $E^2<0$ の電位幅 [V]。電子の drift がある A/C の根を `sheath.zhao.upstream_band_tolerance` または `sheath.zhao.upstream_field_floor_v_m` で受理したときだけ 0 より大きい |
| `surface_current_model_upstream_field_deficit_V_m` | その帯の内側の場の不足 $\sqrt{-\min E^2}$ [V/m]。上流プラズマが供給しなければならない外部の場で、`sheath.zhao.upstream_field_floor_v_m` と比べる |
| `surface_current_model_ambient_electron_density_m3` | 解かれた上流電子 Maxwellian の密度。z-high の電子流入はこの密度で注入する。固定入射モデルでは設定の電子密度。横流れモデルでも設定の電子密度を書くが、電子流入は外部根の端の分布の表から注入する |
| `surface_current_model_electron_current_density_A_m2`, `surface_current_model_ion_current_density_A_m2` | signed electron / ion 電流密度 |
| `surface_current_model_pe_emission_current_density_A_m2`, `surface_current_model_pe_escape_current_density_A_m2`, `surface_current_model_pe_return_current_density_A_m2` | signed PE 電流密度。emission と escape は正、return は負 |
| `surface_current_model_pe_escape_particle_current_A` | 外向き PE 粒子が運ぶ signed 電流なので負 |
| `surface_current_model_net_current_density_A_m2` | 全 channel の表面正味電流密度。外部根の定常条件の残差で、0 に近い |
| `surface_current_model_electron_inflow_access_potential_V`, `surface_current_model_electron_inflow_face` | electron inflow の access potential と face。reservoir は上流の 0 V |
| `surface_current_model_pe_outflow_barrier_potential_V`, `surface_current_model_pe_outflow_barrier_face` | PE outflow barrier の電位と face。PE inactive では 0。固定入射モデルの `B_out`・`B_nw` では準中性接合点の帯の電位で、access potential と違う |

face 番号は `1..6 = x_low, x_high, y_low, y_high, z_low, z_high` です。

`surface_current_model_*` の電位・電流は初期根の値です。ただし `surface_current_model_top_field_V_m` は現在の根の法線電場です。`outflow_refresh_batches>0` では、現在の外部根を
`summary.txt` の `matching_plane_*` と `matching_plane_history.csv` で読みます。

| 項目 | `matching_plane_history.csv` の契約 |
| --- | --- |
| 生成条件 | `output.enabled=true`、`output.history.stride_batches>0`、`sheath.closure="zero_current"` または `"fixed_reservoir"`、`outflow_refresh_batches>0` |
| 1 行 | 先頭の `batch`, `simulated_time_s` と下表の 19 状態列。全体で 21 列 |
| 時刻 | その batch の電荷 commit と外部根の更新を終えた後の状態。次の batch はこの外部根を使う |
| Python | `result.matching_plane_history`。最後の状態は `result.receipts.matching_plane_state` |
| 再開 | CSV 自体は使わない。最後の状態を `summary.txt` に保存し、再開時は放出源（スペクトル）から外部根を再構成する。固定入射モデルは `matching_plane_branch` の枝から解き直す |

| `summary.txt` の receipt | `matching_plane_history.csv` の列 | 意味 |
| --- | --- | --- |
| `matching_plane_displacement_C_m2` | `D_H_C_m2` | BEACH 側 $\epsilon_0\langle E_z(H^-)\rangle$（零モード）。`e_bottom_zero` ではセル総電荷 / 面積 |
| `surface_current_model_top_field_V_m` | `E_top_sheath_V_m` | 現在の外部根の $E_z(H^+)$ [V/m] |
| `matching_plane_top_cell_mean_V_m` | `E_top_cell_mean_V_m` | 零モードの $E_\mathrm{bottom}+Q/(\epsilon_0A)$ [V/m]。一様外部 E0 は別に加算 |
| `matching_plane_phi_V` | `phi_H_V` | 外部根の壁電位 $\phi_0$。z-high 面平均電位の基準 |
| `matching_plane_electron_inward_flux_m2_s`, `matching_plane_ion_inward_flux_m2_s` | `electron_inward_flux_m2_s`, `ion_inward_flux_m2_s` | 外部根の electron / ion 吸収 target の数束 |
| `matching_plane_electron_access_potential_V`, `matching_plane_photoelectron_barrier_potential_V` | `electron_access_potential_V`, `photoelectron_barrier_potential_V` | 流入の経路の最低電位と、外向き電子を反射させる電位。Zhao の Type A では共に $\phi_m$、Type B / C では 0。固定入射モデルの access は `A`・`B_out` の谷（他は 0）、barrier は `B_out`・`B_nw` では帯の電位。横流れモデルは access と barrier が共に上端面と内層の端の間の最低電位 |
| `matching_plane_ion_access_potential_V` | `ion_access_potential_V` | 常に 0 |
| `matching_plane_photoelectron_outward_flux_m2_s`, `matching_plane_photoelectron_mean_normal_energy_eV` | `photoelectron_outward_flux_m2_s`, `photoelectron_mean_normal_energy_eV` | 外部根の放出源の束と平均法線エネルギー。初期根では Zhao モデルは表面放出、固定入射モデルは表面から解いた解で z-high を上向きに横切る電子。更新後は窓の観測流出 |
| `matching_plane_photoelectron_spectrum_m2_s` | `matching_plane_spectrum_history.csv` | 外部根の放出源の法線運動エネルギー別の束。145 個の値を空白区切りで 1 行に書く。全て 0 なら放出源は初期根のもの（束と平均だけを書く）、正の値があれば合計が `matching_plane_photoelectron_outward_flux_m2_s` に等しい |
| `matching_plane_electron_outward_flux_m2_s`, `matching_plane_ion_outward_flux_m2_s` | `electron_outward_flux_m2_s`, `ion_outward_flux_m2_s` | 電子: `sheath.coupling.include_reflected_electrons` で外部源に含めた、反射して z-high を抜けた上流電子の窓の束（含めなければ 0）。イオン: 使わないため 0 |
| `matching_plane_photoelectron_return_flux_m2_s`, `matching_plane_photoelectron_escape_flux_m2_s` | `photoelectron_return_flux_m2_s`, `photoelectron_escape_flux_m2_s` | 放出源を外部根の障壁で分けた return / escape。固定入射モデルの escape は上端面から除く分（脱出と置き換え） |
| `matching_plane_secondary_share` | `secondary_share` | そのバッチで追跡した SEE の脱出に充てた外部根の脱出束の割合。SEE なしなら 0、PE なしなら 1 |
| `secondary_budget_residual_a_m2` | `secondary_budget_residual_a_m2` | 表面収支に組み込めなかった SEE の帯電電流 [A/m²]。PE ありなら SEE の脱出が外部根の脱出電流を超えた分、PE なしなら SEE が放出されなかったバッチの外部根の脱出電流。通常 0 |
| `matching_plane_iterations` | `iterations` | 採用した外部根の数。初期根を 1 と数える |
| `matching_plane_residual` | `residual` | 直前の更新での放出源の最大相対変化。弱連成の固定点に近づくと小さくなる |
| `matching_plane_branch` | なし | 現在の外部根の枝（Zhao は `A` / `B` / `C`、固定入射モデルは閉じ方の枝）。固定入射モデルの再開に必要で、無い checkpoint からは再開しない |

Python の `MatchingPlaneState` では `top_sheath_field_v_m` と `top_cell_mean_field_v_m` で法線場を読みます。
旧出力で未記録なら `None` です。

`matching_plane_state_valid=F` の summary にある状態 receipt は使えません。放出源の収支は
`photoelectron_outward_flux_m2_s = photoelectron_return_flux_m2_s + photoelectron_escape_flux_m2_s` を満たします。

スペクトルの bin `j` は、`j=1` が $[0, 1\,\text{meV})$、`j=2..145` が 1 meV から 1 keV までを 1 桁 24 個に分けた対数 bin で、
境界は $10^{-3}\cdot10^{(j-2)/24}$ eV です。1 keV 以上は最後の bin に数えます。`matching_plane_spectrum_history.csv` は
外部根を更新した batch ごとに、その更新で採用した源の正の bin を 1 行ずつ書きます。間隔は `output.history.stride_batches` によりません。
根が見つからずに直前の根を保った更新では書きません。

明示的な split `[fields.periodic]` では z-high 面平均電位を $\phi_0$ に固定するため、要素電位履歴と
`mesh_potential.csv` の電位は上流プラズマ 0 V 基準です。`e_top_from_sheath` では電位差にも外部根の法線場が寄与します。
電位の絶対値は $\phi_0$ を通じて外部モデルの branch と近似に依存します。

`matching_plane_photoelectron_*` という名前は PE + SEE の合算源・スペクトル・外部根の帰還／脱出束を表します。
PE の設定放出量は PE だけの値です。新しい履歴は 21 列です。公開済みの17・19列履歴の読込は期限を設けず維持し、
再開時に列を追加して原子的に置き換えます。17列履歴の SEE は0、旧行の未記録電場は NaN（Python は None）です。
旧8列の top reference 履歴は、過去の switch が off なので追加の rms 2列を0として移行します。

### 二次電子放出の診断

| ファイル／キー | 意味 |
|---|---|
| `secondary_emission_history.csv` | SEE 有効な入射種ごと、受理バッチごとに rank 合計の 1 行。履歴間隔とは独立 |
| `hits`, `emitted_count` | SEE 有効なマクロ粒子命中数と実際の放出マクロ個数 |
| `emitted_charge_c` | 放出粒子が運ぶ signed 電荷 [C]、負。反作用電荷は逆符号 |
| `mean_yield` | モデル収率の和／命中数。世代上限の命中も含み、命中なしは 0 |
| `generation_capped_count` | 世代上限で抑えた放出予定マクロ個数。その反作用電荷は置かない |
| `secondary_incident_species_<index>`, `particles.secondary_emission.max_generations` | 有効な入射種と世代上限 |
| `secondary_emission_hits`, `secondary_emission_count`, `secondary_emitted_charge_C` | summary の累積命中数・放出個数・signed 放出電荷 |
| `secondary_yield_sum`, `secondary_mean_yield`, `secondary_generation_capped_count` | summary の累積収率和・命中平均収率・抑えた個数 |

既存の種別 ledger の `emitted_from_surface_C`、`absorbed_on_surface_C`、`escaped_to_infinity_C` で SEE の移送を確認できます。
個数・電荷・収率和は再開時に引き継ぎます。SEE の飛行状態と途中の更新窓は保存しません。

## 履歴

| ファイル | 生成条件 | 列と解釈 | Python |
| --- | --- | --- | --- |
| `charge_history.csv` / `charge_history.bin` | `output.enabled=true` かつ `output.history.stride_batches>0` | CSV 列は `batch`, `processed_particles`, `rel_change`, `elem_idx`, `charge_C` | `result.history.charge` |
| `potential_history.csv` / `potential_history.bin` | `output.enabled=true`、`output.history.potential=true`、`output.history.stride_batches>0` | CSV 列は `batch`, `elem_idx`, `potential_V` | `result.history.potential` |
| `top_reference_history.csv` | `output.enabled=true`、`output.history.potential=true`、`output.history.stride_batches>0`、`[domain]` の box あり | `batch`, `simulated_time_s`, `z_high_m`, `sample_n`, `potential_mean_V`, `potential_std_V`, `potential_min_V`, `potential_max_V`, `switch_phi_rms_mismatch_V`, `switch_Ez_rms_mismatch_V_m` | `result.top_reference_history` |
| `matching_plane_history.csv` | 外部根の更新があり、stride 有効 | [21 列の外部状態](#zhao_stationary) | `result.matching_plane_history` |
| `matching_plane_spectrum_history.csv` | 外部根の更新があり、stride 有効。外部根を更新した batch ごと | [bin ごとの外部源スペクトル](#zhao_stationary) | `result.matching_plane_spectrum_history` |
| `fixed_current_history.csv` | 固定電流 closure があり、stride 有効 | [8 列の窓合計](#固定電流の倍率) | `result.fixed_current_history` |

[`output.history.format`](Parameters.md#outputhistory) は要素別の電荷・電位に適用します。既定の `"csv"` は要素ごとに 1 行、
`"binary"` はスナップショットごとに 1 レコードです。基準電位などのスカラー履歴は CSV です。
`load_run` は履歴ごとに `.bin` を優先し、無ければ `.csv` を使います。バイナリの不正なヘッダ、
メッシュとの要素数不一致、書きかけのレコードは、履歴にアクセスしたときに `ValueError` になります。

バイナリ版 1 は 32 バイトのヘッダと固定長のレコードで構成されます。バイト順は書き込み処理系に従い、
Python はヘッダのマーカーから判定します。整数は符号付き、実数は IEEE 754 float64 です。

| 範囲 | フィールド順 |
| --- | --- |
| ヘッダ | 8 バイトの magic（電荷 `BEACHCH1`、電位 `BEACHPH1`）、int32 の版（1）、int32 の型コード（8）、int32 の要素数、int32 の予約領域（0）、int64 のバイト順マーカー（`0x0102030405060708`） |
| 電荷レコード | int32 の batch、int32 の pad（0）、int64 の累積処理粒子数、float64 の相対変化量、要素順の float64 電荷 [C] |
| 電位レコード | int32 の batch、int32 の pad（0）、要素順の float64 電位 [V] |

`top_reference_history.csv` の基準は box の z-high 面平均であり、無限遠電位や plasma 電位ではありません。
要素相対電位は同じ batch の要素電位履歴と結合し、
`potential_V - potential_mean_V` として求めます。

外部根を更新した run では `result.receipts.matching_plane_state` と `result.matching_plane_history` を使うと、列番号を
手作業で管理せず typed receipt として参照できます。

### 固定電流の倍率

固定電流 closure は、粒子追跡で得た species 別の合計電荷を目標値へ一律の倍率で合わせます。
`fixed_current_history.csv` は、その追跡値と目標値を history の書き出し間隔ごとに合計して記録します。
`charge_ledger.csv` の倍率は run 全体の累積値なので、時間変化はこのファイルで読みます。

| 列 | 意味 |
| --- | --- |
| `batch`, `simulated_time_s` | 窓の最後の accepted batch と、その後の模擬時刻 |
| `window_batches` | 窓に含まれる accepted batch 数。通常は `output.history.stride_batches`、run の最初と再開直後は短い |
| `species_idx` | 1 始まりの species index。`surface_net` 行は 0 |
| `channel` | `absorbed`、`emission`、`escape`。窓内で target を適用した channel だけを書く。窓の最後に `surface_net` 行を 1 つ書く |
| `tracked_charge_C` | 粒子追跡で得た signed charge の窓合計 [C]。emission は表面へ残る電荷 |
| `target_charge_C` | 外部 closure の目標 signed charge の窓合計 [C] |
| `target_over_tracked` | `target_charge_C / tracked_charge_C`。追跡値が 0 なら `nan` |

`surface_net` 行は、全 species が表面へ置いた正味電荷（吸収 + 放出の反作用）の窓合計です。
`tracked_charge_C` は closure 前の追跡値、`target_charge_C` は closure 後に実際に置いた値です。
外部根（`sheath.closure = "zero_current"`）の run では、closure 後の値は丸め誤差の範囲で 0 になります。
0 にならない batch があると、最初とその後 10000 batch ごとに標準エラーへ警告を出します。
追跡した SEE の脱出が根の脱出束を超えた batch などが該当し、その電荷はセルの正味電荷として残ります。

`absorbed` と `emission` の `target_over_tracked` は、その窓で標本の weight に掛けた倍率の平均です。
`escape` は表面電荷に反映せず、目標と追跡の差を ledger の補正として記録します。
外部モデルとセル内の追跡が整合していれば、どの channel も MC 雑音の範囲で 1 になります。
種ごとに 1 から系統的にずれる場合、固定電流は追跡と異なる電流の配分を課しています。

## mesh 電位

| 項目 | `mesh_potential.csv` の契約 |
| --- | --- |
| 生成条件 | `output.enabled=true` かつ `output.final.mesh_potential=true` |
| 列 | `elem_idx`, `potential_V` |
| 解釈 | 各要素重心の電位 [V] |
| Python | `result.mesh.mesh_potential_v` |
| 再開 | 使用しない |

| field model | 電位へ含める項 |
| --- | --- |
| 共通 | 自己項を解析的 P0 triangle panel kernel で評価 |
| finite periodic2 | 指定された image shell を加算 |
| `cached_kneq0` | cached 非零 mode と設定された物理的 zero mode を合成 |

## charge ledger

| 項目 | `charge_ledger.csv` の契約 |
| --- | --- |
| 生成条件 | `output.enabled=true` かつ charge ledger state あり |
| 1 行 | 1 species の signed charge、補正、weight、粒子数。全 25 列を下表に示す |
| Python | `result.ledger` の `ChargeLedgerEntry` |
| 再開 | `summary.txt` に ledger metadata がある場合は必須 |

Python reader は、旧版でヘッダに存在しない補正列には従来の既定値を使います。
ヘッダに存在する数値列の空欄や、ヘッダと列数が異なる行はエラーになります。

列順は次のとおりです。

| 列 | 意味 |
| --- | --- |
| `batch` | ledger state が対応する batch |
| `species_idx` | 1 始まりの species index |
| `injected_from_remote_C` | 外部から注入された signed charge [C] |
| `emitted_from_surface_C` | 表面から放出された signed charge [C] |
| `absorbed_on_surface_C` | 表面へ吸収された signed charge [C] |
| `escaped_to_infinity_C` | 軌道追跡で得た raw escape charge [C] |
| `discarded_unresolved_C` | 未解決 discard の signed charge [C] |
| `neutral_return_correction_C` | closed PE の neutral-return 補正 [C] |
| `neutral_return_weight_scale` | neutral-return に使った weight scale |
| `neutral_return_unresolved_fraction` | neutral-return の未解決率 |
| `fixed_absorbed_target_charge_C` | fixed-current の吸収 target [C] |
| `fixed_absorbed_weight_scale` | 吸収標本へ適用した weight scale |
| `fixed_emission_target_charge_C` | fixed-current の放出 target [C] |
| `fixed_emission_weight_scale` | 放出標本へ適用した weight scale |
| `fixed_current_correction_C` | 外部 closure が表面電荷へ加えた補正 [C] |
| `fixed_absorbed_applied_charge_C` | 吸収 target と同値の互換 alias |
| `fixed_emission_applied_charge_C` | 放出 target と同値の互換 alias |
| `fixed_escape_target_charge_C` | 外部 escape target [C] |
| `fixed_escape_applied_charge_C` | escape target と同値の互換 alias |
| `fixed_escape_correction_C` | target と raw escape の差 [C] |
| `injected_count` | 注入したマクロ粒子数 |
| `emitted_count` | 表面から放出したマクロ粒子数 |
| `absorbed_count` | 表面へ吸収したマクロ粒子数 |
| `escaped_count` | escape したマクロ粒子数 |
| `discarded_unresolved_count` | 未解決 discard のマクロ粒子数 |

### `summary.txt` の companion receipt

| receipt | 内容 |
| --- | --- |
| `charge_ledger_nspecies`, `charge_ledger_batch_count` | ledger の species 数と batch |
| `charge_ledger_surface_charge_before_C`, `charge_ledger_surface_charge_after_C` | 表面電荷 stock の更新前後 |
| `charge_ledger_residual_C`, `charge_ledger_discarded_unresolved_abs_C` | 保存残差と unresolved 絶対電荷 |
| `charge_ledger_neutral_return_correction_C`, `charge_ledger_fixed_current_correction_C` | closure 補正の合計 |
| `charge_ledger_fixed_absorbed_applied_charge_C`, `charge_ledger_fixed_emission_applied_charge_C` | 表面 fixed-current target の合計 |
| `charge_ledger_raw_escape_charge_C`, `charge_ledger_fixed_escape_target_charge_C`, `charge_ledger_fixed_escape_applied_charge_C`, `charge_ledger_fixed_escape_correction_C` | raw escape、target、互換 alias、補正 |
| `charge_ledger_fixed_applied_surface_net_charge_C` | fixed-current が表面へ適用した正味電荷 |
| `charge_ledger_fixed_pe_continuity_residual_C` | PE active 時の fixed PE 連続条件残差 |

### 判定規則

| 確認対象 | 一緒に読む値 | 判定上の注意 |
| --- | --- | --- |
| 外部 escape | `escaped_to_infinity_C`, `fixed_escape_target_charge_C`, `fixed_escape_correction_C` | raw trajectory 値は上書きされない。escape 補正は表面要素へ deposit されない |
| 保存残差 | `charge_ledger_residual_C` と上表の surface / local-flight / unresolved の before / after | stock、外部 flux、neutral-return、fixed-current の補正を含む |
| `fixed_current` の標本分散 | `absorbed_count`, `emitted_count`, raw charge, `fixed_absorbed_weight_scale`, `fixed_emission_weight_scale` | count が 1 なら target 全量が 1 標本の要素へ局所化される |
| closed PE | raw absorption、unresolved 値、`neutral_return_correction_C`, `neutral_return_unresolved_fraction` | 総電荷が閉じても未解決率は別に確認する |

既存 reader 向けの出力 alias と、内部 ledger が保持する同値の target は次の対応です。

| 出力 alias | 内部 target |
| --- | --- |
| `fixed_absorbed_applied_charge_C` | `fixed_absorbed_target_charge_C` |
| `fixed_emission_applied_charge_C` | `fixed_emission_target_charge_C` |
| `fixed_escape_applied_charge_C` | `fixed_escape_target_charge_C` |

小さい保存残差は要素別の標本収束を保証しません。粒子数、ray 数、batch 幅、乱数 seed を変えた電荷分布の
収束を別に確認してください。基本的な照合手順は
[charge ledger を確認する](../guide/OutputGuide.md#charge-ledger)にあります。

## 適応 batch の診断

`run.batch.adaptive.max_nonzero_mode_potential_step_v > 0` の場合、次の receipt を `summary.txt` に記録します。

| receipt | 内容 |
| --- | --- |
| `simulated_time_s` | accepted trial までの模擬時間 |
| `periodic2_max_nonzero_mode_potential_step_V` | 設定した非零 mode 電位変化上限 |
| `adaptive_nonzero_mode_rejected_trials` | 棄却した trial の累積数 |
| `adaptive_nonzero_mode_last_batch_duration_s` | 最終 accepted batch の duration |
| `adaptive_nonzero_mode_last_potential_step_V` | 最終 accepted batch の非零 mode 電位変化 |
| `adaptive_nonzero_mode_omp_threads` | adaptive restart で固定する OpenMP thread 数 |

棄却 trial は履歴や ledger へ出力されません。

## 再開に使うファイル

`output.checkpoint.stride_batches > 0` では、accepted batch の commit 後に次の構造を更新します。
`output.checkpoint.stride_batches=0` でも、正常終了時の最終 checkpoint は出力されます。

この節の「完全」は**再開用ファイル一式の transaction が完全**という意味です。要求した実行の完了は
`summary.txt` の `batches == run.batch_count` で別に判定します。

```text
<output.dir>/
├── checkpoint_complete.txt
├── checkpoint_latest.txt
└── checkpoints/
    ├── slot0/
    └── slot1/
```

### 各 checkpoint の内容

| ファイル | 必須条件 | 形式と役割 |
| --- | --- | --- |
| `summary.txt` | 常に必須 | `key=value` の統計、schema、fingerprint、ledger stock |
| `charges.csv` | 常に必須 | `elem_idx`, `charge_C` の要素電荷 |
| `rng_state.txt` / `rng_state_rankNNNNN.txt` | schema v10 以前の checkpoint だけ（serial は前者、MPI は全 rank 分） | 旧 RNG 状態。存在を確認するだけで読み込まない |
| `macro_residuals.csv` | schema v8 以降で manifest が宣言した場合 | `species_idx`, `face`, `residual`。global な macro 粒子数残差 |
| `charge_ledger.csv` | summary / manifest に ledger metadata がある場合 | [25 列の species ledger](#charge-ledger) |
| `checkpoint_complete.txt` | schema v8 以降で必須 | `schema_version`, `state`, `batches`, `mpi_world_size`, `macro_residuals_present`, `charge_ledger_present` |

再開時の `charges.csv`、`macro_residuals.csv`、`charge_ledger.csv` は、各行に所定数の数値が必要です。
空欄、行をまたぐ値の補完、Fortran 自由形式入力の `/` や繰り返し指定（`3*0.0` など）は受け付けません。
数値の前後の空白と `D` 指数表記、旧 2 列形式の残差ファイルは引き続き読み込めます。

### 更新と自動選択

| 段階 | 契約 |
| --- | --- |
| 更新 | 非 active slot を書き終えてから `checkpoint_latest.txt` を原子的に切り替える。保持は最大 2 世代 |
| 探索 | `run.restart.from` 直下の最終出力と `slot0` / `slot1` を検査する。`output.checkpoint.resume = "auto"` では先に `output.dir` で同じ検査をし、完全な checkpoint があればそれを読む |
| 選択 | 必須ファイルが揃う load 可能な候補のうち、`batches` が最大のものを選ぶ |
| index 障害 | `checkpoint_latest.txt` が欠落、破損、古い場合も、完了 manifest を持つ slot を回収する |
| 不整合 | 必須ファイル、mesh fingerprint、保存状態の配列形状が不一致なら停止する。乱数は (seed, batch, slot, ...) で決まる PCG64 の counter-based 乱数で状態を持たないので、MPI rank 数は保存時と違ってよい。モデル・粒子種の設定変更はハッシュで照合しない |

`run.restart.from` は読み込み元だけを変更し、新しい出力は `output.dir` に書きます。

### 出力先の世代

`output.dir` にある BEACH の成果物は、いつも 1 つの run の世代にそろえます。root rank が history writer を
開く前に、次を行います。

| 実行 | `output.dir` への処理 |
| --- | --- |
| 新規実行（`[run.restart]` なし。`output.checkpoint.resume = "auto"` では `output.dir` に完全な checkpoint が無い場合） | まず前の run の最終出力と `checkpoints/slot0`、`slot1` から `summary.txt` と `checkpoint_complete.txt` を、続けて `checkpoint_latest.txt` を削除し、どれも再開候補でなくする。次に、今回は書かないかもしれない CSV とバイナリの history ファイル、`mesh_potential.csv`、`performance_profile.csv` を削除する |
| 再開 | 各 history から checkpoint の `batches` より後のデータと、末尾の不完全な行・レコードを除く。変更があれば CSV を原子的に置き換え、バイナリを切り詰める。履歴を追記する場合は出力先にある履歴と同じ形式を指定する |

削除するのは上の名前のファイルだけで、出力先にある他のファイルとディレクトリには触れません。
`run.restart.from` のディレクトリは読むだけで変更しません。再開時に形式を変更する場合は、
別の `output.dir` を指定します。新しい履歴は再開後のバッチから始まります。

定期 checkpoint を書く batch では、history を flush してから完了 manifest を公開します。このため、再開できる
checkpoint の `batches` までの history 行とレコードはすべて完全で、再開後の history も Python reader の厳密な検査
（batch の単調増加、要素の重複・欠落なし）を通ります。

新規実行が途中で止まった場合、出力先の直下には `summary.txt` がないので `load_run` では読めません。
今回の run が定期 checkpoint を 1 つ以上書いていれば、その checkpoint から再開できます。最初の定期 checkpoint
より前に止まった場合は、前の run の checkpoint をすでに無効化しているので再開できる checkpoint はありません。
同じ入力のまま実行し直すだけで続きから始めるには、`output.checkpoint.resume = "auto"` を設定しておきます。
前の run の checkpoint から続けたい場合は、新規実行ではなく再開してください。前の run を残したまま別の
条件で始める場合は、新規実行の前に出力先を分けてください。

### Schema 世代

| schema | 契約 |
| --- | --- |
| v6 | `macro_residuals.csv` は `species_idx,face,residual`。`face=0` は従来 source、`1..6` は boundary face。旧 2 列形式 `species_idx,residual` も読込可能 |
| v8 以降 | 書き始めに `state=in_progress` を公開する。summary、charges、全 rank の RNG、manifest 宣言済み residual / ledger を閉じてから `state=complete` を原子的に公開する |
| v9 | matching-plane の accepted feedback、potential、return / escape flux、反復 receipt を `summary.txt` に保存する |
| v10（現行） | model / species / response-content fingerprint を廃止。v2〜v9 は引き続き読み、旧識別子は無視する。mesh 識別子と状態配列の形式は維持 |

schema v8 以降では `checkpoint_complete.txt` 自体が必須です。直下の最終出力に新旧世代のファイルが混在した
場合、そのディレクトリを選ばず、完全な periodic slot へ戻ります。

設定変更はハッシュで照合せず、保存電荷と統計を現在の条件へ引き継ぎます。以前の条件との比較には
設定ファイルと summary の具体的な値を使ってください。mesh fingerprint の不一致は、`charges.csv` の要素対応を
保証できないため停止します。Python reader の `result.receipts.model_fingerprint` と `result.receipts.species_fingerprint` は過去の出力用の
任意属性として残り、現行出力では `None` になります。

online implicit の bracket node と step-subdivision node は永続 table や checkpoint state ではありません。
`continuation` は `summary.txt` に保存した accepted response から restart seed の再構成を試み、再構成できなければ
minimum-energy bootstrap に戻ります。どの policy も必要な response を同じ Zhao contract から直接再評価するため、
`matching_query.csv` や自動探索点の fingerprint はありません。

実際の操作は[実行・再開する](../guide/Execution.md)を参照してください。

## Python から読む

各ファイルの属性または専用属性の有無は[ファイル生成条件](#ファイル生成条件)の同じ行に示しています。
代表的な typed 属性は次のように読みます。

```python
from beach import load_run

result = load_run("outputs/tutorial")
print(result.charges)
print(result.ledger)
print(result.receipts.field_reconstruction)
print(result.receipts.matching_plane_state)
```

| 出力 | Python 属性 |
| --- | --- |
| `charges.csv` | `result.charges` |
| `charge_ledger.csv` | `result.ledger` |
| field reconstruction receipt | `result.receipts.field_reconstruction` |
| 外部状態の summary | `result.receipts.matching_plane_state` |
| `matching_plane_history.csv` | `result.matching_plane_history` |

`summary.txt` と `charges.csv` は必須です。mesh、履歴、ledger、field reconstruction、外部状態は
対応する出力がある場合だけ読み込まれます。

`matching_plane_state_valid` が false なら、reader は
`matching_plane_state` と `matching_plane_history` を accepted state として公開しません。

別のケースでは `outputs/tutorial` を実際の `output.dir` に置き換えます。class と属性の詳細は
[Python 後処理 API](PythonPostprocessAPI.md)、物理・数値的な受理判断は
[計算結果の妥当性確認](../guide/ValidationGuide.md)を参照してください。
