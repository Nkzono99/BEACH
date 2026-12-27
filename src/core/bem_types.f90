!> シミュレーション設定・統計・メッシュ・粒子・衝突情報の主要データ型を定義する。
module bem_types
  use bem_kinds, only: dp, i32, i64
  use bem_outflow_spectrum, only: outflow_spectrum_bins
  implicit none

  integer(i32), parameter :: bc_open = 0_i32
  integer(i32), parameter :: bc_reflect = 1_i32
  integer(i32), parameter :: bc_periodic = 2_i32
  integer(i32), parameter :: bc_redistributed_reflect = 3_i32

  integer(i32), parameter :: surface_model_insulator = 1_i32
  integer(i32), parameter :: surface_model_conductor = 2_i32
  integer(i32), parameter :: surface_model_dielectric = 3_i32

  !> 粒子の追跡・衝突・境界 event が使う解決済みの領域と乱数 seed。
  !! 入力の has_*、外部場の角度指定、solver の選択や batch 制御は含めない。
  type :: particle_domain_config
    integer(i32) :: rng_seed = 12345_i32
    logical :: use_box = .false.
    real(dp) :: box_min(3) = [-1.0d0, -1.0d0, -1.0d0]
    real(dp) :: box_max(3) = [1.0d0, 1.0d0, 1.0d0]
    integer(i32) :: bc_low(3) = [bc_open, bc_open, bc_open]
    integer(i32) :: bc_high(3) = [bc_open, bc_open, bc_open]
    character(len=16) :: field_bc_mode = 'free'
  end type particle_domain_config

  !> photo ray に必要な領域、解決済み batch 幅、反射回数上限。
  type, extends(particle_domain_config) :: photo_raycast_config
    real(dp) :: batch_duration = 0.0d0
    integer(i32) :: raycast_max_bounce = 16_i32
  end type photo_raycast_config

  !> 粒子ごとの適応サブステップと step の伸長（`particles.tracking.*`）。
  type :: sim_substep_config
    !> step 候補の中点電場が前回受理した中点電場からこの割合より大きく変わり、その差が step の仕事に換算して
    !! 1e-4 eV を超えるときは step を半分にして取り直す。0 で無効。
    real(dp) :: field_change_max = 0.0d0
    !> 1 つの dt を半分にする回数の上限（最小 sub-step は dt/2^n）。
    integer(i32) :: max_halvings = 6_i32
    !> 場の変化が小さい領域で step を `dt_s` の 2^n 倍まで伸ばす（opt-in）。有効時に `field_change_max` が 0 なら 0.05 を使う。
    logical :: growth = .false.
    integer(i32) :: growth_max = 5_i32
    !> 伸長時の仕事の床値を運動エネルギーのこの割合にする（1e-4 eV との大きい方）。
    real(dp) :: growth_energy_fraction = 1.0d-2
  end type sim_substep_config

  !> 場の solver の選択と tree/FMM パラメータ（`fields.solver.*`）。
  type :: sim_solver_config
    character(len=16) :: method = 'auto'
    character(len=16) :: normalization = 'si'
    real(dp) :: length_scale = 1.0d0
    real(dp) :: tree_theta = 0.5d0
    logical :: has_tree_theta = .false.
    integer(i32) :: tree_leaf_max = 16_i32
    logical :: has_tree_leaf_max = .false.
    integer(i32) :: tree_min_nelem = 256_i32
    !> 'auto' selects single precision unless the mesh contains a floating conductor.
    character(len=8) :: near_field_precision = 'auto'
  end type sim_solver_config

  !> periodic2 の遠方補正と Ewald・cache 設定（`fields.periodic.*`）。
  type :: sim_periodic_config
    integer(i32) :: image_layers = 1_i32
    character(len=16) :: far_correction = 'none'
    real(dp) :: ewald_alpha = 0.0d0
    integer(i32) :: ewald_layers = 4_i32
    character(len=256) :: cache_dir = ''
    real(dp) :: generation_tolerance = 1.0d-8
  end type sim_periodic_config

  !> 1 step で複数の box 面 event が起きた粒子の扱い（`particles.tracking.multiple_box_events.*`）。
  type :: sim_box_events_config
    character(len=32) :: policy = 'abort'
    character(len=32) :: retry_backend = 'none'
    integer(i32) :: soft_discard_count_grace = 1000_i32
    real(dp) :: soft_discard_fraction_limit = 1.0d-6
    real(dp) :: soft_discard_abs_charge_limit = 1.0d-12
  end type sim_box_events_config

  !> 入力と run 制御の設定。physics へは必要な親 component だけを渡す。
  type, extends(photo_raycast_config) :: sim_config
    real(dp) :: dt = 1.0d-9
    integer(i32) :: batch_count = 1_i32
    integer(i32) :: max_step = 400
    type(sim_substep_config) :: substep
    !> accepted batch の表面電荷の相対変化がこの値を下回ったら、`batch_count` 前でも run を終える。0 は無効。
    real(dp) :: tol_rel = 0.0d0
    real(dp) :: q_floor = 1.0d-30
    type(sim_solver_config) :: solver
    type(sim_periodic_config) :: periodic
    real(dp) :: e0(3) = 0.0d0
    real(dp) :: b0(3) = 0.0d0
    real(dp) :: phi_infty = 0.0d0
    !> バッチ粒子の rank 配分。`static` は rank ごとに固定分割、`shared` は全 rank 共有の slot pool を chunk 単位で取り合う。
    character(len=8) :: particle_distribution = 'static'
    !> `shared` で 1 回の claim が取る slot 数。
    integer(i32) :: particle_pool_chunk = 64_i32
    type(sim_box_events_config) :: box_events
    integer(i32) :: injection_face_phi_grid_n = 3_i32
  end type sim_config

  !> adaptive batch（非零 mode の電位変化で batch 幅を縮める）の状態。summary の adaptive_nonzero_mode_* キー。
  type :: adaptive_nonzero_mode_stats
    integer(i64) :: rejected_trials = 0_i64
    real(dp) :: last_batch_duration = 0.0_dp
    real(dp) :: last_potential_step = 0.0_dp
    integer(i32) :: omp_threads = 0_i32
  end type adaptive_nonzero_mode_stats

  !> 外部シースの receipt。summary の matching_plane_* キー（top_field_v_m は surface_current_top_field_v_m）。
  type :: matching_plane_stats
    logical :: state_valid = .false.
    real(dp) :: displacement_c_m2 = 0.0_dp
    real(dp) :: phi_v = 0.0_dp
    ! Recomputed from the restored external root and snapshot; not persisted in checkpoints.
    real(dp) :: top_field_v_m = 0.0_dp
    real(dp) :: top_cell_mean_v_m = 0.0_dp
    !> 外部根の応答。壁へ向かう電子・イオンの流入束と、Type A の電子が越える経路の極小電位（それ以外は 0）。
    !! 光電子・二次電子の外部障壁も同じ経路電位で、イオンの access 電位は常に上流の 0 V。
    real(dp) :: electron_inward_flux_m2_s = 0.0_dp
    real(dp) :: ion_inward_flux_m2_s = 0.0_dp
    real(dp) :: electron_access_potential_v = 0.0_dp
    !> 外向きに抜けた放出電子・反射電子の外部障壁の電位。Zhao モデルでは electron_access_potential_v と同じで、
    !! 固定入射モデルの B_out・B_nw では準中性接合点の帯。再開時は外部根から作り直すので読み戻さない。
    real(dp) :: photoelectron_barrier_potential_v = 0.0_dp
    !> 外部根へ与えた外側源。H 外向きの放出電子束と平均法線エネルギー、そのうち反射して抜けた上流電子の束。
    real(dp) :: photoelectron_outward_flux_m2_s = 0.0_dp
    real(dp) :: photoelectron_mean_normal_energy_ev = 0.0_dp
    real(dp) :: electron_outward_flux_m2_s = 0.0_dp
    real(dp) :: photoelectron_return_flux_m2_s = 0.0_dp
    real(dp) :: photoelectron_escape_flux_m2_s = 0.0_dp
    !> 外部根の光電子源に使った H 外向きスペクトル [1/(m2 s)]、bin 別。全て 0 は表面放出の半 Maxwell 源。
    real(dp) :: photoelectron_spectrum_m2_s(outflow_spectrum_bins) = 0.0_dp
    integer(i32) :: iterations = 0_i32
    real(dp) :: residual = 0.0_dp
    !> 外部根の枝（Zhao は A / B / C、固定入射モデルは閉じ方の枝）。固定入射モデルの再開はこの枝から解き直す。
    character(len=5) :: outer_branch = ''
    real(dp) :: secondary_share = 0.0_dp
    real(dp) :: secondary_budget_residual_a_m2 = 0.0_dp
  end type matching_plane_stats

  !> 処理済み粒子数、吸着/脱出数、バッチ数、最終相対変化量を集計する統計型。
  type :: sim_stats
    integer(i64) :: processed_particles = 0_i64
    integer(i64) :: absorbed = 0_i64
    integer(i64) :: escaped = 0_i64
    integer(i64) :: escaped_boundary = 0_i64
    integer(i64) :: survived_max_step = 0_i64
    integer(i64) :: multiple_box_events_retry_attempted = 0_i64
    integer(i64) :: multiple_box_events_retry_resolved = 0_i64
    integer(i64) :: multiple_box_events_soft_discarded = 0_i64
    real(dp) :: multiple_box_events_soft_discarded_abs_charge = 0.0_dp
    !> 適応サブステップ: 半分にした dt step の数、その中で受理した sub-step の総数、半分化の上限に達した step の数。
    integer(i64) :: adaptive_substep_halved_steps = 0_i64
    integer(i64) :: adaptive_substeps = 0_i64
    integer(i64) :: adaptive_substep_depth_limited_steps = 0_i64
    !> step 伸長で `dt_s` より長く進めた push の数。
    integer(i64) :: adaptive_grown_steps = 0_i64
    integer(i32) :: batches = 0
    real(dp) :: last_rel_change = -1.0d0
    real(dp) :: simulated_time = 0.0_dp
    !> 最後に受理した batch で使った一様外部電場 [V/m]。summary の field_reconstruction_e0_V_m。まだ無ければ偽。
    logical :: has_prescribed_e = .false.
    real(dp) :: prescribed_e(3) = 0.0_dp
    !> 非零 mode の電位変化で batch 幅を縮める adaptive batch の状態。
    type(adaptive_nonzero_mode_stats) :: adaptive_nonzero_mode
    !> shared particle pool の claim 回数と、claim の critical 区間で費やした秒数（全 rank 合計）。
    integer(i64) :: particle_pool_claims = 0_i64
    real(dp) :: particle_pool_claim_seconds = 0.0_dp
    !> 外部シース（Zhao 根と z-high の matching-plane）の receipt。summary と checkpoint に出る。
    type(matching_plane_stats) :: matching_plane
    integer(i64) :: secondary_emission_hits = 0_i64
    integer(i64) :: secondary_emission_count = 0_i64
    integer(i64) :: secondary_generation_capped_count = 0_i64
    real(dp) :: secondary_emitted_charge_c = 0.0_dp
    real(dp) :: secondary_yield_sum = 0.0_dp
  end type sim_stats

  !> 種ごとのマクロ粒子端数を保持し、再開時にも注入期待値を保つ。
  type :: injection_state
    real(dp), allocatable :: macro_residual(:)
    real(dp), allocatable :: boundary_macro_residual(:, :)
  end type injection_state

  !> 三角形頂点と前計算幾何量、要素電荷を保持する境界要素メッシュ型。
  type :: mesh_type
    integer(i32) :: nelem = 0
    real(dp), allocatable :: v0(:, :)
    real(dp), allocatable :: v1(:, :)
    real(dp), allocatable :: v2(:, :)
    real(dp), allocatable :: e1(:, :)
    real(dp), allocatable :: e2(:, :)
    real(dp), allocatable :: e1e2_sq(:)
    real(dp), allocatable :: centers(:, :)
    real(dp), allocatable :: normals(:, :)
    real(dp), allocatable :: bb_min(:, :)
    real(dp), allocatable :: bb_max(:, :)
    real(dp), allocatable :: panel_area(:)
    real(dp), allocatable :: panel_edge_length(:, :)
    real(dp), allocatable :: panel_edge_outward(:, :, :)
    real(dp), allocatable :: q_elem(:)
    integer(i32), allocatable :: elem_mesh_id(:)
    integer(i32), allocatable :: elem_surface_model(:)
    real(dp), allocatable :: elem_epsilon_r(:)
    integer(i32), allocatable :: elem_vacuum_sign(:)
    real(dp) :: grid_bb_min(3) = 0.0d0
    real(dp) :: grid_bb_max(3) = 0.0d0
    integer(i32) :: grid_ncell(3) = 1_i32
    real(dp) :: grid_inv_cell(3) = 1.0d0
    real(dp) :: grid_cell_size(3) = 1.0d0
    integer(i32), allocatable :: grid_cell_start(:)
    integer(i32), allocatable :: grid_cell_elem(:)
    logical :: use_collision_grid = .false.
    logical :: periodic2_collision_ready = .false.
    !> prepare_periodic2_collision_mesh が解決した周期軸・非周期軸・周期長。ray query のたびに解き直さない。
    integer(i32) :: periodic2_axes(2) = 0_i32
    integer(i32) :: periodic2_free_axis = 0_i32
    real(dp) :: periodic2_len(2) = 0.0d0
  end type mesh_type

  !> 粒子の位置・速度・物性値・生存フラグをSoA形式で保持する型。
  !! 配列長は容量で、有効な粒子は先頭 `n` 個。利用側は `1:n` だけを読む。
  type :: particles_soa
    integer(i32) :: n = 0
    real(dp), allocatable :: x(:, :)
    real(dp), allocatable :: v(:, :)
    real(dp), allocatable :: q(:)
    real(dp), allocatable :: m(:)
    real(dp), allocatable :: w(:)
    integer(i32), allocatable :: species_id(:)
    !> `photo_raycast` の放出元要素。表面起源でない粒子は -1。
    integer(i32), allocatable :: source_element(:)
    logical, allocatable :: alive(:)
  end type particles_soa

  !> 衝突有無、命中要素番号、線分パラメータ、交点座標を返す衝突結果型。
  type :: hit_info
    logical :: has_hit = .false.
    integer(i32) :: elem_idx = -1
    real(dp) :: t = 0.0d0
    real(dp) :: pos(3) = 0.0d0
    integer(i32) :: image_shift(2) = 0_i32
    real(dp) :: pos_wrapped(3) = 0.0d0
  end type hit_info

contains

  !> 受理済み batch があり、その相対電荷変化が有効な閾値 `sim%tol_rel` を下回っていれば真。
  pure logical function charge_rel_change_threshold_reached(sim, stats) result(reached)
    type(sim_config), intent(in) :: sim
    type(sim_stats), intent(in) :: stats

    reached = sim%tol_rel > 0.0d0 .and. stats%batches > 0 .and. stats%last_rel_change < sim%tol_rel
  end function charge_rel_change_threshold_reached

end module bem_types
