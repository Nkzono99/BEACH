!> 粒子注入モジュールのサンプリング分岐を重点的に検証するテスト。
!! reservoir 面と photo ray は batch 生成が使う counter-based の 1 粒子 API（`sample_reservoir_face_particle_counter`、
!! `sample_photo_ray_slot`、`photo_ray_macro_weight`）で検査する。
program test_injection_sampling
  use bem_kinds, only: dp, i32, i64
  use bem_constants, only: k_boltzmann, qe, kelvin_per_ev, pi
  use bem_types, only: mesh_type, sim_config, bc_open, bc_reflect, bc_periodic
  use bem_mesh, only: init_mesh, prepare_periodic2_collision_mesh
  use bem_injection, only: &
    seed_rng, sample_uniform_positions, sample_shifted_maxwell_velocities, &
    compute_inflow_flux_from_drifting_maxwellian, compute_inflow_flux_from_kappa, &
    compute_face_area_from_bounds, &
    compute_macro_particles_for_batch, sample_reservoir_face_particle_counter, sample_photo_ray_slot, &
    photo_ray_macro_weight, sample_tabulated_face_particle_counter
  use bem_status_codes, only: collision_query_ok, collision_query_image_limit
  use bem_random_stream, only: random_uniform
  use test_support, only: test_init, test_begin, test_end, test_summary, &
                          assert_true, assert_equal_i32, assert_close_dp
  implicit none

  integer(i32), parameter :: rng_seed = 4242_i32
  type(mesh_type) :: mesh, failure_mesh
  type(sim_config) :: sim, failure_sim
  real(dp), allocatable :: v(:, :), x(:, :), w_photo(:)
  integer(i32), allocatable :: emit_elem(:), photo_status(:), photo_bounce(:)
  real(dp) :: gamma_in, gamma_cut, area, residual, expected_vn, expected_w, w_hit
  real(dp) :: ray_dir(3), tri_v0(3, 2), tri_v1(3, 2), tri_v2(3, 2)
  real(dp) :: contiguous_sample(3, 5), strided_sample(6, 10), next_contiguous, next_strided
  integer(i32) :: n_macro, n_emit
  integer :: i
  real(dp), parameter :: rare_tail_a(6) = [0.0_dp, 4.0_dp, 6.0_dp, 8.0_dp, 10.0_dp, 12.0_dp]
  real(dp), parameter :: rare_tail_reference(6) = [ &
                         3.9894228040143268e-1_dp, 7.145258432405667e-6_dp, 1.5635697959709664e-10_dp, &
                         7.550262411946499e-17_dp, 7.474560254589328e-25_dp, 1.4605201169845548e-34_dp &
                         ]

  call test_init(23)

  call seed_rng()

  call test_begin('sampling_preserves_strided_output_and_rng_state')
  do i = 1, 2
    strided_sample = -999.0_dp
    call seed_rng([867_i32])
    if (i == 1) then
      call sample_uniform_positions([-2.0_dp, 1.0_dp, 4.0_dp], [3.0_dp, 2.0_dp, 4.0_dp], contiguous_sample)
    else
      call sample_shifted_maxwell_velocities([1.0_dp, 2.0_dp, 3.0_dp], 1.0_dp, contiguous_sample, &
                                             thermal_speed=2.0_dp, sigma_cutoff=0.5_dp)
    end if
    call random_uniform(next_contiguous)
    call seed_rng([867_i32])
    if (i == 1) then
      call sample_uniform_positions([-2.0_dp, 1.0_dp, 4.0_dp], [3.0_dp, 2.0_dp, 4.0_dp], strided_sample(1:6:2, 1:10:2))
    else
      call sample_shifted_maxwell_velocities([1.0_dp, 2.0_dp, 3.0_dp], 1.0_dp, strided_sample(1:6:2, 1:10:2), &
                                             thermal_speed=2.0_dp, sigma_cutoff=0.5_dp)
    end if
    call random_uniform(next_strided)
    call assert_true(all(strided_sample(1:6:2, 1:10:2) == contiguous_sample), 'strides changed sampled values')
    call assert_true(all(strided_sample(2:6:2, :) == -999.0_dp), 'sampling overwrote unselected rows')
    call assert_true(all(strided_sample(:, 2:10:2) == -999.0_dp), 'sampling overwrote unselected columns')
    call assert_close_dp(next_strided, next_contiguous, 0.0_dp, 'strides changed the following RNG draw')
  end do
  call test_end()

  call test_begin('thermal_velocity_sampling')
  allocate (x(3, 16), v(3, 16))
  call sample_shifted_maxwell_velocities( &
    [10.0d0, -5.0d0, 2.0d0], 2.0d0, v(:, 1:8), thermal_speed=3.0d0, sigma_cutoff=0.5d0 &
    )
  call assert_true( &
    all(abs(v(:, 1:8) - spread([10.0d0, -5.0d0, 2.0d0], dim=2, ncopies=8)) <= 1.5d0), &
    'thermal_speed branch should honor sigma_cutoff' &
    )
  call sample_shifted_maxwell_velocities( &
    [10.0d0, -5.0d0, 2.0d0], 2.0d0, v(:, 9:16), temperature_k=500.0d0, thermal_speed=0.0d0 &
    )
  call assert_true( &
    all(v(:, 9:16) == spread([10.0d0, -5.0d0, 2.0d0], dim=2, ncopies=8)), &
    'explicit zero thermal_speed should override temperature_k' &
    )
  call test_end()

  call test_begin('legacy_samplers_fill_box_and_match_maxwellian_moments')
  call check_legacy_sampler_moments()
  call test_end()

  call test_begin('rare_tail_inflow_flux')
  do i = 1, size(rare_tail_a)
    gamma_in = compute_inflow_flux_from_drifting_maxwellian( &
               1.0_dp, 1.0_dp, k_boltzmann, [-rare_tail_a(i), 0.0_dp, 0.0_dp], [1.0_dp, 0.0_dp, 0.0_dp] &
               )
    call assert_close_dp( &
      gamma_in, rare_tail_reference(i), max(1.0e-12_dp*rare_tail_reference(i), tiny(1.0_dp)), &
      'rare-tail inflow flux mismatch' &
      )
  end do
  call test_end()

  call test_begin('rare_tail_reservoir_sampling')
  call sample_reservoir_slots( &
    'x_low', [-1.0_dp, -0.1_dp, -0.1_dp], [-1.0_dp, 0.1_dp, 0.1_dp], [-8.0_dp, 0.0_dp, 0.0_dp], &
    k_boltzmann, 1.0_dp, 0.0_dp, 0.0_dp, x, v &
    )
  call assert_true(all(v(1, :) > 0.0_dp), 'rare positive tail collapsed to zero normal velocity')
  call test_end()

  call test_begin('inflow_flux')
  gamma_in = compute_inflow_flux_from_drifting_maxwellian( &
             1.0d10, 400.0d0, 1.0d-26, [0.0d0, 0.0d0, 3.0d0], [0.0d0, 0.0d0, 1.0d0] &
             )
  call assert_true(gamma_in > 0.0d0, 'inflow flux should be positive for inward drift')
  gamma_cut = compute_inflow_flux_from_drifting_maxwellian( &
              1.0d10, 400.0d0, 1.0d-26, [0.0d0, 0.0d0, 3.0d0], [0.0d0, 0.0d0, 1.0d0], vmin_normal=2.0d3 &
              )
  call assert_true(gamma_cut > 0.0d0, 'cutoff inflow flux should remain positive')
  call assert_true(gamma_cut < gamma_in, 'cutoff inflow flux should be smaller than full inflow flux')
  call test_end()

  call test_begin('face_area')
  area = compute_face_area_from_bounds('x_low', [-1.0d0, -2.0d0, -3.0d0], [-1.0d0, 2.0d0, 3.0d0])
  call assert_close_dp(area, 24.0d0, 1.0d-12, 'face area (x_low) mismatch')
  area = compute_face_area_from_bounds('y_high', [-4.0d0, 1.0d0, -1.5d0], [4.0d0, 1.0d0, 2.5d0])
  call assert_close_dp(area, 32.0d0, 1.0d-12, 'face area (y_high) mismatch')
  call test_end()

  call test_begin('boundary_reservoir_launch_on_face')
  call sample_reservoir_slots( &
    'x_low', [-1.0d0, -0.5d0, -0.25d0], [-1.0d0, 0.5d0, 0.25d0], [2.0d0, 0.0d0, 0.0d0], &
    1.0d0, 700.0d0, 0.0d0, 0.0d0, x, v &
    )
  call assert_true(all(x(1, :) > -1.0d0 .and. x(1, :) < 1.0d0), 'reservoir launch should be strictly inside the box')
  ! One representable step inward and no untracked launch jitter: every particle starts on the same normal plane.
  call assert_true(all(x(1, :) == nearest(-1.0_dp, 1.0_dp)), 'reservoir launch should start one ulp inside the face')
  call assert_true(all(x(2, :) >= -0.5d0 .and. x(2, :) <= 0.5d0), 'reservoir y positions should stay in the opening')
  call assert_true(all(x(3, :) >= -0.25d0 .and. x(3, :) <= 0.25d0), 'reservoir z positions should stay in the opening')
  call assert_true(all(v(1, :) > 0.0d0), 'reservoir normal velocities should be inward')
  call test_end()

  call test_begin('boundary_reservoir_barrier_shift')
  call sample_reservoir_slots( &
    'x_low', [-1.0d0, -0.1d0, -0.1d0], [-1.0d0, 0.1d0, 0.1d0], [3.0d0, 0.0d0, 0.0d0], &
    1.0d0, 0.0d0, 4.0d0, 0.0d0, x(:, 1:4), v(:, 1:4) &
    )
  expected_vn = sqrt(5.0d0)
  do i = 1, 4
    call assert_close_dp(v(1, i), expected_vn, 1.0d-10, 'barrier-corrected normal speed mismatch')
  end do
  call test_end()

  call test_begin('boundary_reservoir_vmin_cutoff')
  call sample_reservoir_slots( &
    'x_low', [-1.0d0, -0.1d0, -0.1d0], [-1.0d0, 0.1d0, 0.1d0], [0.0d0, 0.0d0, 0.0d0], &
    k_boltzmann, 1.0d0, 0.0d0, 2.5d0, x, v &
    )
  call assert_true(all(v(1, :) >= 2.5d0), 'reservoir vmin_normal should raise the normal speed floor')
  call test_end()

  call test_begin('tabulated_face_spectrum_follows_bin_fluxes')
  call check_tabulated_face_spectrum()
  call test_end()

  tri_v0(:, 1) = [0.0d0, 0.0d0, 0.05d0]
  tri_v1(:, 1) = [1.0d0, 0.0d0, 0.05d0]
  tri_v2(:, 1) = [0.0d0, 1.0d0, 0.05d0]
  tri_v0(:, 2) = [1.0d0, 1.0d0, 0.05d0]
  tri_v1(:, 2) = [0.0d0, 1.0d0, 0.05d0]
  tri_v2(:, 2) = [1.0d0, 0.0d0, 0.05d0]
  call init_mesh(mesh, tri_v0, tri_v1, tri_v2)

  sim = sim_config()
  sim%use_box = .true.
  sim%batch_duration = 0.5d0
  sim%raycast_max_bounce = 16_i32
  sim%box_min = [0.0d0, 0.0d0, 0.0d0]
  sim%box_max = [1.0d0, 1.0d0, 1.0d0]
  sim%bc_low = [bc_open, bc_open, bc_open]
  sim%bc_high = [bc_open, bc_open, bc_open]
  ray_dir = [0.0d0, 1.0d0, -0.2d0]
  ray_dir = ray_dir/sqrt(sum(ray_dir*ray_dir))

  allocate (w_photo(10), emit_elem(10), photo_status(10), photo_bounce(10))
  call test_begin('photo_raycast_open')
  call cast_photo_slots( &
    mesh, sim, [0.49d0, 0.49d0, 1.0d0], [0.51d0, 0.51d0, 1.0d0], ray_dir, 1.0d0, 1.0d0, 10_i32, n_emit, 0.0d0 &
    )
  call assert_true(all(photo_status == collision_query_ok), 'photo_raycast open boundary query status mismatch')
  call assert_equal_i32(n_emit, 0_i32, 'photo_raycast open boundary should not emit particles')
  call test_end()

  call test_begin('photo_raycast_reflect')
  sim%bc_low(2) = bc_reflect
  sim%bc_high(2) = bc_reflect
  w_hit = photo_ray_macro_weight( &
          'z_high', [0.49d0, 0.49d0, 1.0d0], [0.51d0, 0.51d0, 1.0d0], ray_dir, 2.0d0, -1.0d0, sim%batch_duration, 10_i32 &
          )
  expected_w = 2.0d0*(0.02d0*0.02d0*abs(ray_dir(3)))*sim%batch_duration/(1.0d0*10.0d0)
  call assert_close_dp(w_hit, expected_w, 1.0d-14, 'photo ray weight should match the projected-current budget')
  call cast_photo_slots( &
    mesh, sim, [0.49d0, 0.49d0, 1.0d0], [0.51d0, 0.51d0, 1.0d0], ray_dir, 1.0d0, w_hit, 10_i32, n_emit, 0.0d0 &
    )
  call assert_equal_i32(n_emit, 10_i32, 'photo_raycast reflect boundary should emit all rays')
  call assert_true(all(w_photo(1:n_emit) == w_hit), 'every emitted photo ray should carry the ray weight')
  call assert_true(all(v(3, 1:n_emit) > 0.0d0), 'photo_raycast emitted normal speed should be outward')
  call assert_true(all(emit_elem(1:n_emit) >= 1_i32), 'photo_raycast emit_elem should be positive')
  call assert_true(all(emit_elem(1:n_emit) <= mesh%nelem), 'photo_raycast emit_elem should be in range')
  call test_end()

  call test_begin('photo_raycast_cutoff')
  call cast_photo_slots( &
    mesh, sim, [0.49d0, 0.49d0, 1.0d0], [0.51d0, 0.51d0, 1.0d0], ray_dir, 0.0d0, 1.0d0, 10_i32, n_emit, 2.5d0 &
    )
  call assert_equal_i32(n_emit, 10_i32, 'photo_raycast cutoff run should emit all rays')
  call assert_true(all(v(3, 1:n_emit) >= 2.5d0), 'photo_raycast cutoff should raise normal speed floor')
  call test_end()

  call test_begin('photo_raycast_periodic')
  sim%bc_low(2) = bc_periodic
  sim%bc_high(2) = bc_periodic
  call cast_photo_slots( &
    mesh, sim, [0.49d0, 0.49d0, 1.0d0], [0.51d0, 0.51d0, 1.0d0], ray_dir, 1.0d0, 1.0d0, 10_i32, n_emit, 0.0d0 &
    )
  call assert_equal_i32(n_emit, 10_i32, 'photo_raycast periodic boundary should emit all rays')
  call test_end()

  call test_begin('photo_raycast_in_box')
  tri_v0(:, 1) = [0.20d0, 0.20d0, 0.80d0]
  tri_v1(:, 1) = [1.20d0, 0.20d0, 0.80d0]
  tri_v2(:, 1) = [0.20d0, 1.20d0, 0.80d0]
  tri_v0(:, 2) = [0.20d0, 0.20d0, 0.60d0]
  tri_v1(:, 2) = [0.90d0, 0.20d0, 0.60d0]
  tri_v2(:, 2) = [0.20d0, 0.90d0, 0.60d0]
  call init_mesh(mesh, tri_v0, tri_v1, tri_v2)
  sim%bc_low = [bc_open, bc_open, bc_open]
  sim%bc_high = [bc_open, bc_open, bc_open]
  ray_dir = [0.0d0, 0.0d0, -1.0d0]
  call cast_photo_slots( &
    mesh, sim, [0.29d0, 0.29d0, 1.0d0], [0.31d0, 0.31d0, 1.0d0], ray_dir, 1.0d0, 1.0d0, 1_i32, n_emit, 0.0d0 &
    )
  call assert_equal_i32(n_emit, 1_i32, 'photo_raycast should emit from in-box element')
  call assert_equal_i32(emit_elem(1), 2_i32, 'photo_raycast should ignore out-of-box element')
  call test_end()

  call test_begin('photo_raycast_periodic2')
  tri_v0(:, 1) = [0.20d0, -0.05d0, 0.05d0]
  tri_v1(:, 1) = [0.40d0, -0.05d0, 0.05d0]
  tri_v2(:, 1) = [0.20d0, 0.15d0, 0.05d0]
  tri_v0(:, 2) = [0.70d0, 0.70d0, 0.60d0]
  tri_v1(:, 2) = [0.90d0, 0.70d0, 0.60d0]
  tri_v2(:, 2) = [0.70d0, 0.90d0, 0.60d0]
  call init_mesh(mesh, tri_v0, tri_v1, tri_v2)
  sim%field_bc_mode = 'periodic2'
  sim%bc_low = [bc_periodic, bc_periodic, bc_open]
  sim%bc_high = [bc_periodic, bc_periodic, bc_open]
  call prepare_periodic2_collision_mesh(mesh, sim)
  ray_dir = [0.0d0, 0.0d0, -1.0d0]
  call cast_photo_slots( &
    mesh, sim, [0.245d0, 0.995d0, 1.0d0], [0.255d0, 1.005d0, 1.0d0], ray_dir, 1.0d0, 1.0d0, 1_i32, n_emit, 0.0d0 &
    )
  call assert_equal_i32(n_emit, 1_i32, 'photo_raycast periodic2 should emit from wrapped hit')
  call assert_true(x(2, 1) > sim%box_min(2), 'photo_raycast periodic2 wrapped y should be strictly inside the primary cell')
  call assert_true(x(2, 1) < sim%box_max(2), 'photo_raycast periodic2 should use wrapped emission position')
  call test_end()

  call test_begin('photo_raycast_periodic2_normal_offset_wraps')
  tri_v0(:, 1) = [0.20d0, 0.90d0, 0.50d0]
  tri_v1(:, 1) = [0.80d0, 0.90d0, 0.50d0]
  tri_v2(:, 1) = [0.20d0, 1.10d0, 0.30d0]
  tri_v0(:, 2) = [0.70d0, 0.70d0, 0.60d0]
  tri_v1(:, 2) = [0.90d0, 0.70d0, 0.60d0]
  tri_v2(:, 2) = [0.70d0, 0.90d0, 0.60d0]
  call init_mesh(mesh, tri_v0, tri_v1, tri_v2)
  call prepare_periodic2_collision_mesh(mesh, sim)
  call cast_photo_slots( &
    mesh, sim, [0.30d0, 1.0d0 - 2.5d-13, 1.0d0], [0.40d0, 1.0d0 - 1.25d-13, 1.0d0], ray_dir, 1.0d0, 1.0d0, 1_i32, &
    n_emit, 0.0d0 &
    )
  call assert_equal_i32(n_emit, 1_i32, 'photo_raycast periodic2 seam case should emit one particle')
  call assert_true(x(2, 1) > sim%box_min(2), 'normal-offset emission should wrap above the periodic low face')
  call assert_true(x(2, 1) < sim%box_max(2), 'normal-offset emission should stay below the periodic high face')
  call test_end()

  call test_begin('photo_raycast_max_bounce')
  tri_v0(:, 1) = [0.0d0, 0.0d0, 0.05d0]
  tri_v1(:, 1) = [1.0d0, 0.0d0, 0.05d0]
  tri_v2(:, 1) = [0.0d0, 1.0d0, 0.05d0]
  tri_v0(:, 2) = [1.0d0, 1.0d0, 0.05d0]
  tri_v1(:, 2) = [0.0d0, 1.0d0, 0.05d0]
  tri_v2(:, 2) = [1.0d0, 0.0d0, 0.05d0]
  call init_mesh(mesh, tri_v0, tri_v1, tri_v2)
  sim%field_bc_mode = 'free'
  sim%bc_low(2) = bc_periodic
  sim%bc_high(2) = bc_periodic
  ray_dir = [0.0d0, 1.0d0, -0.2d0]
  ray_dir = ray_dir/sqrt(sum(ray_dir*ray_dir))

  sim%raycast_max_bounce = 2_i32
  call cast_photo_slots( &
    mesh, sim, [0.49d0, 0.49d0, 1.0d0], [0.51d0, 0.51d0, 1.0d0], ray_dir, 1.0d0, 1.0d0, 10_i32, n_emit, 0.0d0 &
    )
  call assert_true(all(photo_status == collision_query_ok), 'photo_raycast max bounce query status mismatch')
  call assert_equal_i32(n_emit, 0_i32, 'photo_raycast max bounce should terminate rays before emission')
  call test_end()

  call test_begin('photo_raycast_collision_status')
  call configure_photo_collision_failure_fixture(failure_mesh, failure_sim)
  call cast_photo_slots( &
    failure_mesh, failure_sim, [0.0d0, 0.0d0, 1.0d0], [1.0d0, 1.0d0, 1.0d0], [0.0d0, 0.0d0, -1.0d0], 0.0d0, 1.0d0, &
    4_i32, n_emit, 0.0d0 &
    )
  call assert_true(all(photo_status(1:4) == collision_query_image_limit), 'photo collision status mismatch')
  call assert_true(all(photo_bounce(1:4) == 0_i32), 'photo collision failure bounce mismatch')
  call assert_equal_i32(n_emit, 0_i32, 'incomplete photo collision query must not emit particles')
  call test_end()

  call test_begin('macro_particles_clamp')
  residual = -0.2d0
  call compute_macro_particles_for_batch( &
    0.0d0, 0.0d0, 1.0d0, [0.0d0, 0.0d0, 0.0d0], &
    [-1.0d0, -1.0d0, -1.0d0], [1.0d0, 1.0d0, 1.0d0], &
    'z_low', [-0.5d0, -0.5d0, -1.0d0], [0.5d0, 0.5d0, -1.0d0], &
    1.0d0, 10.0d0, residual, n_macro &
    )
  call assert_equal_i32(n_macro, 0_i32, 'macro count should clamp to zero for negative budget')
  call assert_close_dp(residual, 0.0d0, 1.0d-12, 'macro residual clamp mismatch')
  call test_end()

  call test_begin('kappa_3d_deep_negative_wall_flux_energy_and_see_yield')
  call check_kappa_deep_negative_wall(-100.0_dp)
  call check_kappa_deep_negative_wall(-400.0_dp)
  call test_end()

  call test_begin('kappa_tabulated_conditional_tangential_energy')
  call check_kappa_tabulated_tangential()
  call test_end()

  call test_summary()

contains

  !> 遠方エネルギーの bin 表からの面注入（外部モデルが置き換えて戻す電子）が、bin ごとの数流束の割合、bin 内で一様な
  !! 遠方エネルギー、障壁で写した法線速度 v_n^2 = 2E/m - barrier を再現することを確かめる。
  !! 負の遠方エネルギー（遠方に存在しない、面より上で折り返す電子）も、障壁が負（加速）なら面へ届く。
  subroutine check_tabulated_face_spectrum()
    integer, parameter :: n = 20000
    real(dp), parameter :: mass = 2.0_dp, barrier = -6.0_dp
    real(dp), parameter :: edges(4) = [-1.0_dp, 0.0_dp, 0.5_dp, 2.0_dp], flux(3) = [1.0_dp, 3.0_dp, 0.0_dp]
    real(dp) :: cumulative(3), position(3), velocity(3), energy, counts(3), mean_low_bin
    integer :: k, bin

    cumulative = [1.0_dp, 4.0_dp, 4.0_dp]/4.0_dp
    counts = 0.0_dp
    mean_low_bin = 0.0_dp
    do k = 1, n
      call sample_tabulated_face_particle_counter( &
        [0.0_dp, 0.0_dp, 0.0_dp], [1.0_dp, 2.0_dp, 3.0_dp], 'z_high', [0.0_dp, 0.0_dp, 3.0_dp], &
        [1.0_dp, 2.0_dp, 3.0_dp], [0.0_dp, 0.0_dp, -1.0_dp], mass, 0.0_dp, edges, cumulative, barrier, &
        rng_seed, int([7, k], i64), position, velocity &
        )
      call assert_true(velocity(3) < 0.0_dp .and. position(3) == nearest(3.0_dp, -1.0_dp), &
                       'tabulated injection must start inward on the face')
      call assert_true(all(velocity(1:2) == 0.0_dp), 'cold tabulated injection keeps the tangential drift')
      energy = 0.5_dp*mass*velocity(3)**2 + 0.5_dp*mass*barrier
      bin = count(energy >= edges(2:3)) + 1
      counts(bin) = counts(bin) + 1.0_dp
      if (bin == 1) mean_low_bin = mean_low_bin + energy
    end do
    call assert_close_dp(counts(1)/real(n, dp), 0.25_dp, 0.015_dp, 'low bin must carry its flux fraction')
    call assert_close_dp(counts(2)/real(n, dp), 0.75_dp, 0.015_dp, 'middle bin must carry its flux fraction')
    call assert_close_dp(counts(3), 0.0_dp, 0.0_dp, 'an empty bin must not be sampled')
    call assert_close_dp(mean_low_bin/counts(1), -0.5_dp, 0.02_dp, 'far energy must be uniform inside the bin')
  end subroutine check_tabulated_face_spectrum

  !> 公開 sampler が箱全体・Maxwell 分布の各軸モーメントを再現することを独立な期待値で確かめる。
  !! 全標本を箱の中心や drift に置く実装、温度から sigma への換算や cutoff の取り違えを検出する。
  subroutine check_legacy_sampler_moments()
    integer, parameter :: n = 4000
    real(dp), parameter :: low(3) = [-2.0_dp, 1.0_dp, 4.0_dp], high(3) = [3.0_dp, 2.0_dp, 6.0_dp]
    real(dp), parameter :: drift(3) = [10.0_dp, -5.0_dp, 2.0_dp]
    ! Variance of a standard normal truncated to [-0.5, 0.5]: 1 - 2 a phi(a) / (2 Phi(a) - 1) at a = 0.5.
    real(dp), parameter :: truncated_variance = 8.0589e-2_dp
    real(dp), allocatable :: samples(:, :)
    real(dp) :: width(3), mean(3), variance(3), sigma
    integer :: axis

    allocate (samples(3, n))
    call seed_rng([20261029_i32])

    call sample_uniform_positions(low, high, samples)
    width = high - low
    call sample_moments(samples, mean, variance)
    do axis = 1, 3
      call assert_true(all(samples(axis, :) >= low(axis) .and. samples(axis, :) <= high(axis)), &
                       'uniform position left the box')
      ! Standard errors are width/sqrt(12 n) for the mean and about 1.4 % for the variance.
      call assert_close_dp(mean(axis), 0.5_dp*(low(axis) + high(axis)), 0.05_dp*width(axis), &
                           'uniform position mean is not the box centre')
      call assert_close_dp(variance(axis), width(axis)**2/12.0_dp, 0.1_dp*width(axis)**2/12.0_dp, &
                           'uniform position variance is not width**2/12')
    end do

    ! m = k_B makes sigma = sqrt(T); the default 6-sigma cutoff changes the variance by ~1e-7.
    sigma = 2.0_dp
    call sample_shifted_maxwell_velocities(drift, k_boltzmann, samples, temperature_k=sigma**2)
    call sample_moments(samples, mean, variance)
    do axis = 1, 3
      call assert_close_dp(mean(axis), drift(axis), 5.0_dp*sigma/sqrt(real(n, dp)), &
                           'Maxwellian velocity mean is not the drift')
      call assert_close_dp(variance(axis), sigma**2, 0.15_dp*sigma**2, &
                           'Maxwellian velocity variance is not k_B T / m')
    end do

    sigma = 3.0_dp
    call sample_shifted_maxwell_velocities(drift, 1.0_dp, samples, thermal_speed=sigma, sigma_cutoff=0.5_dp)
    call sample_moments(samples, mean, variance)
    do axis = 1, 3
      call assert_true(all(abs(samples(axis, :) - drift(axis)) <= 0.5_dp*sigma), &
                       'truncated Maxwellian sample exceeds sigma_cutoff')
      call assert_close_dp(mean(axis), drift(axis), 5.0_dp*sigma*sqrt(truncated_variance/real(n, dp)), &
                           'truncated Maxwellian mean is not the drift')
      call assert_close_dp(variance(axis), sigma**2*truncated_variance, 0.1_dp*sigma**2*truncated_variance, &
                           'truncated Maxwellian variance mismatch')
    end do
  end subroutine check_legacy_sampler_moments

  !> 各軸の標本平均と（母集団）分散を返す。
  subroutine sample_moments(samples, mean, variance)
    real(dp), intent(in) :: samples(:, :)
    real(dp), intent(out) :: mean(3), variance(3)
    integer :: axis

    do axis = 1, 3
      mean(axis) = sum(samples(axis, :))/real(size(samples, 2), dp)
      variance(axis) = sum((samples(axis, :) - mean(axis))**2)/real(size(samples, 2), dp)
    end do
  end subroutine sample_moments

  !> box [-1, 1]^3 の面から、slot k = 1..size(x, 2) の counter で reservoir 粒子を生成する。
  subroutine sample_reservoir_slots(face, pos_low, pos_high, drift, m_particle, temperature_k, barrier, vmin, x, v)
    character(len=*), intent(in) :: face
    real(dp), intent(in) :: pos_low(3), pos_high(3), drift(3), m_particle, temperature_k, barrier, vmin
    real(dp), intent(out) :: x(:, :), v(:, :)
    integer :: k

    do k = 1, size(x, 2)
      call sample_reservoir_face_particle_counter( &
        [-1.0_dp, -1.0_dp, -1.0_dp], [1.0_dp, 1.0_dp, 1.0_dp], face, pos_low, pos_high, drift, m_particle, &
        temperature_k, barrier, vmin, rng_seed, [1_i64, int(k, i64)], x(:, k), v(:, k) &
        )
    end do
  end subroutine sample_reservoir_slots

  !> z_high 面から ray slot k = 1..n_rays を発射し、当たった ray を x/v/w_photo/emit_elem の先頭へ詰める。
  !! 放出は m = 1、T = 0。各 ray の照会 status と bounce は photo_status/photo_bounce に残す。
  subroutine cast_photo_slots(mesh, sim, pos_low, pos_high, ray_direction, normal_drift, w_ray, n_rays, n_emit, vmin)
    type(mesh_type), intent(in) :: mesh
    type(sim_config), intent(in) :: sim
    real(dp), intent(in) :: pos_low(3), pos_high(3), ray_direction(3), normal_drift, w_ray, vmin
    integer(i32), intent(in) :: n_rays
    integer(i32), intent(out) :: n_emit
    real(dp) :: x_ray(3), v_ray(3), w_ray_out
    integer(i32) :: k, elem
    logical :: emitted

    n_emit = 0_i32
    photo_status = collision_query_ok
    photo_bounce = 0_i32
    do k = 1_i32, n_rays
      call sample_photo_ray_slot( &
        mesh, sim, 'z_high', pos_low, pos_high, ray_direction, 1.0_dp, 0.0_dp, normal_drift, w_ray, rng_seed, &
        [int(k, i64), 1_i64], [int(k, i64), 2_i64], x_ray, v_ray, w_ray_out, elem, emitted, photo_status(k), &
        photo_bounce(k), vmin_normal=vmin &
        )
      if (.not. emitted) cycle
      n_emit = n_emit + 1_i32
      x(:, n_emit) = x_ray
      v(:, n_emit) = v_ray
      w_photo(n_emit) = w_ray_out
      emit_elem(n_emit) = elem
    end do
  end subroutine cast_photo_slots

  subroutine configure_photo_collision_failure_fixture(failure_mesh, failure_sim)
    type(mesh_type), intent(out) :: failure_mesh
    type(sim_config), intent(out) :: failure_sim
    real(dp) :: failure_v0(3, 1), failure_v1(3, 1), failure_v2(3, 1)

    failure_v0(:, 1) = [-2048.0d0, 0.0d0, 0.5d0]
    failure_v1(:, 1) = [2049.0d0, 0.0d0, 0.5d0]
    failure_v2(:, 1) = [0.5d0, 1.0d0, 0.5d0]
    call init_mesh(failure_mesh, failure_v0, failure_v1, failure_v2)

    failure_sim = sim_config()
    failure_sim%use_box = .true.
    failure_sim%batch_duration = 0.5d0
    failure_sim%raycast_max_bounce = 4_i32
    failure_sim%field_bc_mode = 'periodic2'
    failure_sim%box_min = [0.0d0, 0.0d0, 0.0d0]
    failure_sim%box_max = [1.0d0, 1.0d0, 1.0d0]
    failure_sim%bc_low = [bc_periodic, bc_periodic, bc_open]
    failure_sim%bc_high = [bc_periodic, bc_periodic, bc_open]
    call prepare_periodic2_collision_mesh(failure_mesh, failure_sim)
  end subroutine configure_photo_collision_failure_fixture

  !> 3D kappa 電子が深い負電位壁 (-100 V, -400 V) へ衝突するとき、数流束・法線/接線/全衝突エネルギー・
  !! Sternglass 重み付き SEE 収率が解析解と一致することを検証する。
  subroutine check_kappa_deep_negative_wall(wall_potential_v)
    real(dp), intent(in) :: wall_potential_v
    integer, parameter :: n_samples = 120000
    real(dp), parameter :: m_e = 9.1093837015e-31_dp
    real(dp), parameter :: n0 = 8.7e6_dp, t_kin_ev = 12.0_dp, kappa_val = 4.5_dp
    real(dp), parameter :: delta_m = 1.2_dp, e_max_ev = 350.0_dp
    real(dp) :: t_k, e_cut_ev, s_ev, barrier_v2, vmin, flux_num, flux_exact
    real(dp) :: pos(3), vel(3), en_ev, et_ev, e_imp_ev
    real(dp) :: sum_en, sum_et, sum_eimp, sum_see
    real(dp) :: expected_mean_comp, expected_mean_imp, expected_see
    integer :: k

    t_k = t_kin_ev*qe/k_boltzmann
    e_cut_ev = -wall_potential_v
    s_ev = (kappa_val - 1.5_dp)*t_kin_ev
    barrier_v2 = 2.0_dp*qe*e_cut_ev/m_e
    vmin = sqrt(barrier_v2)

    flux_num = compute_inflow_flux_from_kappa(n0, t_k, m_e, kappa_val, vmin_normal=vmin)
    flux_exact = n0*sqrt(s_ev*qe/(2.0_dp*pi*m_e))* &
                 exp(log_gamma(kappa_val) - log_gamma(kappa_val - 0.5_dp))/ &
                 (kappa_val - 1.0_dp)*(1.0_dp + e_cut_ev/s_ev)**(1.0_dp - kappa_val)
    call assert_close_dp(flux_num, flux_exact, 1.0e-12_dp*flux_exact, '3D kappa deep-wall inflow flux')

    sum_en = 0.0_dp
    sum_et = 0.0_dp
    sum_eimp = 0.0_dp
    sum_see = 0.0_dp
    do k = 1, n_samples
      call sample_reservoir_face_particle_counter( &
        [0.0_dp, 0.0_dp, 0.0_dp], [1.0_dp, 1.0_dp, 1.0_dp], 'z_high', &
        [0.0_dp, 0.0_dp, 1.0_dp], [1.0_dp, 1.0_dp, 1.0_dp], &
        [0.0_dp, 0.0_dp, 0.0_dp], m_e, t_k, barrier_v2, vmin, &
        rng_seed, [int(nint(e_cut_ev), i64), int(k, i64)], pos, vel, kappa=kappa_val &
        )
      call assert_true(vel(3) < 0.0_dp, 'kappa electron must enter inward')
      en_ev = 0.5_dp*m_e*vel(3)**2/qe
      et_ev = 0.5_dp*m_e*(vel(1)**2 + vel(2)**2)/qe
      e_imp_ev = en_ev + et_ev
      sum_en = sum_en + en_ev
      sum_et = sum_et + et_ev
      sum_eimp = sum_eimp + e_imp_ev
      sum_see = sum_see + sternglass_yield(e_imp_ev, delta_m, e_max_ev)
    end do

    expected_mean_comp = (s_ev + e_cut_ev)/(kappa_val - 2.0_dp)
    expected_mean_imp = 2.0_dp*expected_mean_comp
    expected_see = analytic_kappa_sternglass_yield(s_ev + e_cut_ev, kappa_val, delta_m, e_max_ev)

    call assert_close_dp(sum_en/real(n_samples, dp), expected_mean_comp, 0.025_dp*expected_mean_comp, &
                         '3D kappa mean wall normal energy')
    call assert_close_dp(sum_et/real(n_samples, dp), expected_mean_comp, 0.025_dp*expected_mean_comp, &
                         '3D kappa mean wall tangential energy')
    call assert_close_dp(sum_eimp/real(n_samples, dp), expected_mean_imp, 0.02_dp*expected_mean_imp, &
                         '3D kappa mean wall total impact energy')
    call assert_close_dp(sum_see/real(n_samples, dp), expected_see, 0.015_dp*expected_see, &
                         '3D kappa Sternglass-weighted SEE yield')
  end subroutine check_kappa_deep_negative_wall

  !> 表から法線エネルギーを引くときも、kappa の条件付き接線エネルギー E_perp | E_{n,inf} が
  !! (s + E_{n,inf}) / (kappa - 1) に従うことを検証する。
  subroutine check_kappa_tabulated_tangential()
    integer, parameter :: n_samples = 60000
    real(dp), parameter :: m_e = 9.1093837015e-31_dp
    real(dp), parameter :: t_kin_ev = 12.0_dp, kappa_val = 4.5_dp, e_far_ev = 200.0_dp
    real(dp) :: t_k, s_ev, edges_j(2), cumulative(1), pos(3), vel(3), sum_et, expected_et
    integer :: k

    t_k = t_kin_ev*qe/k_boltzmann
    s_ev = (kappa_val - 1.5_dp)*t_kin_ev
    edges_j = [e_far_ev - 0.01_dp, e_far_ev + 0.01_dp]*qe
    cumulative = [1.0_dp]
    sum_et = 0.0_dp
    do k = 1, n_samples
      call sample_tabulated_face_particle_counter( &
        [0.0_dp, 0.0_dp, 0.0_dp], [1.0_dp, 1.0_dp, 1.0_dp], 'z_high', &
        [0.0_dp, 0.0_dp, 1.0_dp], [1.0_dp, 1.0_dp, 1.0_dp], &
        [0.0_dp, 0.0_dp, 0.0_dp], m_e, t_k, edges_j, cumulative, 0.0_dp, &
        rng_seed, [91_i64, int(k, i64)], pos, vel, kappa=kappa_val &
        )
      sum_et = sum_et + 0.5_dp*m_e*(vel(1)**2 + vel(2)**2)/qe
    end do
    expected_et = (s_ev + e_far_ev)/(kappa_val - 1.0_dp)
    call assert_close_dp(sum_et/real(n_samples, dp), expected_et, 0.02_dp*expected_et, &
                         'tabulated kappa conditional mean tangential energy')
  end subroutine check_kappa_tabulated_tangential

  pure real(dp) function sternglass_yield(energy_ev, delta_m, e_max_ev) result(yield)
    real(dp), intent(in) :: energy_ev, delta_m, e_max_ev
    real(dp) :: ratio

    if (energy_ev <= 0.0_dp) then
      yield = 0.0_dp
      return
    end if
    ratio = energy_ev/e_max_ev
    yield = 7.4_dp*delta_m*ratio*exp(-2.0_dp*sqrt(ratio))
  end function sternglass_yield

  pure real(dp) function analytic_kappa_sternglass_yield(scale_ev, kappa_val, delta_m, e_max_ev) result(mean_yield)
    real(dp), intent(in) :: scale_ev, kappa_val, delta_m, e_max_ev
    integer, parameter :: n_sub = 400
    real(dp), parameter :: x_gl(4) = [-0.8611363115940526_dp, -0.3399810435848563_dp, &
                                      0.3399810435848563_dp, 0.8611363115940526_dp]
    real(dp), parameter :: w_gl(4) = [0.3478548451374538_dp, 0.6521451548625461_dp, &
                                      0.6521451548625461_dp, 0.3478548451374538_dp]
    real(dp) :: dt, t0, t1, t, jac, u, e_ev, pdf
    integer :: i, q

    ! E = scale_ev * t / (1 - t), t in (0, 1).
    ! p(E) dE = kappa*(kappa-1) * u * (1 + u)^(-(kappa+1)) du, u = t/(1-t), du/dt = 1/(1-t)^2.
    dt = 1.0_dp/real(n_sub, dp)
    mean_yield = 0.0_dp
    do i = 1, n_sub
      t0 = real(i - 1, dp)*dt
      t1 = real(i, dp)*dt
      do q = 1, 4
        t = 0.5_dp*(t0 + t1) + 0.5_dp*dt*x_gl(q)
        if (t <= 0.0_dp .or. t >= 1.0_dp) cycle
        u = t/(1.0_dp - t)
        jac = 1.0_dp/(1.0_dp - t)**2
        e_ev = scale_ev*u
        pdf = kappa_val*(kappa_val - 1.0_dp)*u*(1.0_dp + u)**(-(kappa_val + 1.0_dp))
        mean_yield = mean_yield + 0.5_dp*dt*w_gl(q)*sternglass_yield(e_ev, delta_m, e_max_ev)*pdf*jac
      end do
    end do
  end function analytic_kappa_sternglass_yield
end program test_injection_sampling
