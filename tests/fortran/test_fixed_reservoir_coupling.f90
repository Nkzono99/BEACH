!> 固定入射モデル（sheath.closure="fixed_reservoir"）の外部根から作る固定電流 closure と z-high の写像、
!! 観測流出による更新と checkpoint の往復を、sheath-model の実装に頼らない量（BEACH の流入束、半 Maxwell 放出の
!! 脱出割合、表面電荷の収支、sheath-model の公開しきい値関数）で検証する。
program test_fixed_reservoir_coupling
  use bem_kinds, only: dp, i32
  use bem_constants, only: qe, kelvin_per_ev, pi
  use bem_types, only: mesh_type, sim_stats, matching_plane_stats, bc_open, bc_periodic
  use bem_mesh, only: init_mesh
  use bem_app_config, only: app_config, default_app_config, species_from_defaults, particle_inflow_reservoir
  use bem_irradiation_cell_contract, only: irradiation_cell_contract_type, resolve_irradiation_cell_contract
  use bem_surface_current_model, only: surface_current_model_result_type, evaluate_surface_current_model, &
                                       fixed_reservoir_closure, solve_fixed_outflow_closure
  use bem_surface_closure_contract, only: surface_closure_contract_type
  use bem_zhao_outflow_refresh, only: zhao_outflow_refresh_type
  use bem_matching_plane_summary, only: write_matching_plane_summary, read_matching_plane_summary_key, &
                                        matching_plane_summary_key_count
  use bem_injection, only: compute_inflow_flux_from_drifting_maxwellian
  use bem_mpi, only: mpi_context
  use bem_outflow_spectrum, only: outflow_spectrum_bins, outflow_spectrum_edges_ev
  use sheath_model, only: fixed_reservoir_matching_conditions, fixed_reservoir_matching_iteration, maxwellian_electrons, &
                          plane_electron_reflection_threshold_ev, plane_electron_escape_threshold_ev, &
                          fixed_reservoir_input, fixed_reservoir_solver, finite_column_result, maxwellian_emission, SHEATH_OK
  use test_support, only: test_init, test_begin, test_end, test_summary, assert_true, assert_equal_i32, &
                          assert_close_dp, delete_file_if_exists
  implicit none

  real(dp), parameter :: cell_width = 1.0e-4_dp
  real(dp), parameter :: box_height = 1.0e-3_dp
  real(dp), parameter :: inward_speed = 4.0529988897e5_dp
  real(dp), parameter :: pe_temperature_ev = 2.2_dp
  character(len=*), parameter :: summary_path = 'test_fixed_reservoir_coupling_summary_tmp.txt'

  call test_init(6)

  call test_begin('finite_column_monotone_root_closes_the_surface_budget')
  call check_finite_column_root(0.0_dp, 'B')
  call test_end()

  call test_begin('finite_column_valley_root_maps_the_access_potential')
  call check_finite_column_root(inward_speed, 'A')
  call test_end()

  call test_begin('initial_root_starts_from_the_surface_solution_at_the_plane')
  call check_wall_anchored_start()
  call test_end()

  call test_begin('presheath_replaced_class_maps_to_injection_and_targets')
  call check_replaced_class_mapping()
  call test_end()

  call test_begin('outflow_refresh_survives_the_summary_checkpoint')
  call check_refresh_checkpoint_round_trip()
  call test_end()

  call test_begin('outflow_refresh_follows_the_diurnal_upstream')
  call check_refresh_follows_the_sun()
  call test_end()

  call test_summary()

contains

  !> 有限箱の零電流根の closure。種別目標の和（表面へ置く電荷）が 0、目標の符号、上流電子の吸収目標が BEACH の
  !! drifting Maxwell 流入束（access 電位で切った裾）に一致すること、PE の脱出目標が面の外部源（半 Maxwell）の裾
  !! exp(-(phi0 - phi_path)/T_pe) であること、流入写像が設定の電子密度をそのまま使うことを確かめる。
  subroutine check_finite_column_root(electron_drift, expected_branch)
    real(dp), intent(in) :: electron_drift
    character(len=*), intent(in) :: expected_branch
    type(app_config) :: app
    type(mesh_type) :: plate
    type(surface_current_model_result_type) :: result
    type(fixed_reservoir_matching_iteration) :: outer
    type(fixed_reservoir_matching_conditions) :: root
    real(dp) :: area, access_ev, vmin, inflow, source_flux, escape_fraction, net, scale
    integer :: s

    call configure_fixture(plate, app, 'finite_column', 0_i32)
    app%particle_species(1)%drift_velocity(3) = -electron_drift
    call evaluate_surface_current_model(app, result, fixed_outer=outer, plane_height_m=plane_height(app, plate))
    call assert_true(trim(result%model) == 'fixed_reservoir', 'model name must be fixed_reservoir')
    call assert_true(trim(result%outer_branch) == expected_branch, 'unexpected finite-column branch '//result%outer_branch)
    root = outer%conditions()
    call assert_true(trim(root%branch) == expected_branch, 'returned outer state must hold the root')
    area = result%reference_area_m2
    net = 0.0_dp
    scale = 0.0_dp
    do s = 1, 3
      net = net + result%species(s)%absorbed_current_a + result%species(s)%emission_current_a
      scale = max(scale, abs(result%species(s)%absorbed_current_a), abs(result%species(s)%emission_current_a))
    end do
    call assert_close_dp(net, 0.0_dp, 1.0e-8_dp*scale, 'zero-current targets must place no net surface charge')
    call assert_true(result%species(1)%absorbed_current_a < 0.0_dp .and. result%species(2)%absorbed_current_a > 0.0_dp .and. &
                     result%species(3)%emission_current_a > 0.0_dp .and. &
                     result%species(3)%escaped_particle_current_a < 0.0_dp, 'fixed-reservoir target signs')
    ! 遠方の電子は設定の密度・温度・drift の Maxwell 分布で、外部根では密度を調整しない。
    call assert_close_dp(result%species(1)%inflow_reservoir_density_m3, app%particle_species(1)%number_density_m3, &
                         0.0_dp, 'fixed reservoir must inject the configured electron density')
    access_ev = -min(result%phi0_v, result%species(1)%kinetic_path_potential_v, 0.0_dp)
    if (expected_branch == 'A') then
      call assert_true(result%species(1)%kinetic_path_potential_v < 0.0_dp, 'valley root must raise the access energy')
    end if
    vmin = sqrt(2.0_dp*qe*access_ev/app%particle_species(1)%m_particle)
    inflow = compute_inflow_flux_from_drifting_maxwellian( &
             result%species(1)%inflow_reservoir_density_m3, app%particle_species(1)%temperature_k, &
             app%particle_species(1)%m_particle, app%particle_species(1)%drift_velocity, [0.0_dp, 0.0_dp, -1.0_dp], &
             vmin_normal=vmin)
    call assert_close_dp(-result%species(1)%absorbed_current_a/(qe*area), inflow, 1.0e-6_dp*inflow, &
                         'BEACH inflow sampling must reproduce the plane electron inward flux')
    source_flux = result%outer_photoelectron_flux_m2_s
    escape_fraction = exp(-(result%phi0_v - min(result%phi0_v, result%species(3)%outflow_barrier_potential_v))/ &
                          pe_temperature_ev)
    call assert_close_dp(-result%species(3)%escaped_particle_current_a/(qe*area), source_flux*escape_fraction, &
                         1.0e-6_dp*source_flux, 'PE escape target must be the half-Maxwellian tail above the barrier')
    call assert_close_dp(result%species(1)%outflow_barrier_potential_v, result%species(1)%kinetic_path_potential_v, &
                         0.0_dp, 'finite column has no replaced class: barrier equals the path minimum')
    call assert_equal_i32(result%replaced_return_species, 0_i32, 'finite column must not inject replaced electrons')
  end subroutine check_finite_column_root

  !> 初期根は、表面の放出源で表面から解いた解を z-high（mesh の最上点からの高さ H）で評価した状態から始まる。箱を
  !! 外部シースの長さと同程度に高くして、sheath-model の有限箱で表面から直接解いた解（高さ H + height_m）と比べる。
  !! 面電位が表面の解の H での電位に一致し、外部源が表面放出のうち H までの電位降下を越える半 Maxwell の裾で、
  !! 遠方へ脱出する PE が表面から解いた解のもの（壁電位を越える裾）と同じであること、枝を明示しても同じ根から
  !! 始まることを確かめる。
  subroutine check_wall_anchored_start()
    real(dp), parameter :: tall_box = 3.0_dp, column_height = 50.0_dp
    type(app_config) :: app
    type(mesh_type) :: plate
    type(surface_current_model_result_type) :: result, explicit
    type(fixed_reservoir_matching_iteration) :: outer
    type(fixed_reservoir_input) :: surface_input
    type(fixed_reservoir_solver) :: surface_solver
    type(finite_column_result) :: column
    real(dp) :: height, wall, plane, emission_flux, weight
    integer(i32) :: status
    integer :: k
    character(len=256) :: message

    call configure_fixture(plate, app, 'finite_column', 0_i32)
    app%sim%box_max(3) = tall_box
    height = plane_height(app, plate)
    call assert_close_dp(height, tall_box - 2.0e-6_dp, 1.0e-12_dp, 'the plane height is measured from the mesh top')
    call evaluate_surface_current_model(app, result, fixed_outer=outer, plane_height_m=height)

    surface_input%electrons = [maxwellian_electrons(8.7e6_dp, 12.0_dp)]
    surface_input%electron_mass_kg = app%particle_species(1)%m_particle
    surface_input%ion_density_m3 = 8.7e6_dp
    surface_input%ion_entry_speed_mps = inward_speed
    surface_input%ion_temperature_ev = 0.1_dp
    surface_input%ion_mass_kg = app%particle_species(2)%m_particle
    surface_input%emission = maxwellian_emission(64.0e6_dp*sin(pi/3.0_dp), pe_temperature_ev)
    surface_solver%closure = 'finite_column'
    surface_solver%height_m = height + column_height
    call surface_solver%solve_finite_column(surface_input, column, status, message)
    call assert_true(status == SHEATH_OK .and. column%branch == 'B', 'surface solve: '//trim(message))
    wall = column%wall_potential_v
    k = count(column%z_m <= height)
    weight = (height - column%z_m(k))/(column%z_m(k + 1) - column%z_m(k))
    plane = (1.0_dp - weight)*column%potential_v(k) + weight*column%potential_v(k + 1)
    call assert_true(wall - plane > 0.5_dp, 'the tall cell must see a clear drop from the surface to the plane')
    call assert_true(trim(result%outer_branch) == 'B', 'the plane sees the monotone surface branch')
    call assert_close_dp(result%phi0_v, plane, 2.0e-3_dp, 'plane potential must be the surface solution at H')
    emission_flux = result%photoelectron_emission_current_density_a_m2/qe
    call assert_close_dp(result%outer_photoelectron_flux_m2_s, emission_flux*exp(-(wall - plane)/pe_temperature_ev), &
                         1.0e-3_dp*result%outer_photoelectron_flux_m2_s, &
                         'plane source must be the surface emission above the drop to H')
    call assert_close_dp(result%outer_photoelectron_mean_energy_ev, pe_temperature_ev, 1.0e-8_dp, &
                         'a monotone drop keeps the half-Maxwellian temperature')
    call assert_close_dp(-result%species(3)%escaped_particle_current_a/(qe*result%reference_area_m2), &
                         emission_flux*exp(-wall/pe_temperature_ev), 2.0e-3_dp*emission_flux*exp(-wall/pe_temperature_ev), &
                         'escaping PE must be those of the surface solution')
    ! 枝を明示しても、表面からの解と面の根は同じ。
    app%surface_current%fixed_reservoir_branch = 'b'
    call evaluate_surface_current_model(app, explicit, fixed_outer=outer, plane_height_m=height)
    call assert_true(trim(explicit%outer_branch) == 'B', 'an explicit branch must keep that branch')
    call assert_close_dp(explicit%phi0_v, result%phi0_v, 1.0e-9_dp, 'an explicit branch must start from the same root')
  end subroutine check_wall_anchored_start

  !> 外側領域付きの B_nw の面上条件（sheath-model の零電流根から取った値を J=0 に丸めたもの）を closure へ写す。
  !! 外向き電子の 3 区分のしきい値が sheath-model の公開関数と一致し、置き換えて戻す電子が上流電子の種の注入と
  !! 吸収目標に、置き換えられる外向き電子が PE の脱出目標に入り、表面の収支が閉じることを確かめる。
  subroutine check_replaced_class_mapping()
    real(dp), parameter :: electron_in = 5.0423e12_dp, ion_in = 3.5261e12_dp, outward = 1.3754e13_dp
    real(dp), parameter :: escape = 1.3461e12_dp, edges(3) = [-0.7062_dp, -0.3_dp, 0.0_dp]
    real(dp), parameter :: replaced(2) = [1.394e11_dp, 2.0e11_dp]
    type(app_config) :: app
    type(mesh_type) :: plate
    type(irradiation_cell_contract_type) :: cell
    type(fixed_reservoir_matching_conditions) :: plane
    type(surface_current_model_result_type) :: result
    real(dp) :: area, net, scale, k_refl, k_esc
    integer(i32) :: status
    integer :: s
    character(len=256) :: message
    logical :: success

    call configure_fixture(plate, app, 'presheath', 0_i32)
    call resolve_irradiation_cell_contract(app, cell, status, message)
    plane%valid = .true.
    plane%closure = 'presheath'
    plane%branch = 'B_nw'
    plane%plane_potential_v = 5.1132_dp
    plane%plane_field_v_m = 1.63_dp
    plane%electron_path_minimum_v = 0.0_dp
    plane%electron_reflection_potential_v = 0.7062_dp
    plane%electrons = [maxwellian_electrons(8.7e6_dp, 12.0_dp)]
    plane%electron_mass_kg = app%particle_species(1)%m_particle
    plane%ion_reservoir_density_m3 = 8.7e6_dp
    plane%ion_entry_speed_mps = inward_speed
    plane%electron_inward_flux_m2_s = electron_in
    plane%ion_inward_flux_m2_s = ion_in
    plane%emitted_outward_flux_m2_s = outward
    plane%emitted_escape_flux_m2_s = escape
    plane%emitted_return_flux_m2_s = outward - escape
    ! J = e (in - ion - outward + reflected + replaced) = 0.
    plane%emitted_reflected_flux_m2_s = outward - (electron_in + sum(replaced) - ion_in)
    plane%replaced_return_energy_edges_ev = edges
    plane%replaced_return_flux_m2_s = replaced
    call fixed_reservoir_closure(app, plane, cell, result, success, message)
    call assert_true(success, 'B_nw closure: '//trim(message))
    area = result%reference_area_m2
    net = 0.0_dp
    scale = 0.0_dp
    do s = 1, 3
      net = net + result%species(s)%absorbed_current_a + result%species(s)%emission_current_a
      scale = max(scale, abs(result%species(s)%absorbed_current_a), abs(result%species(s)%emission_current_a))
    end do
    call assert_close_dp(net, 0.0_dp, 1.0e-12_dp*scale, 'replaced class must keep the surface budget closed')
    call assert_close_dp(-result%species(1)%absorbed_current_a/(qe*area), electron_in + sum(replaced), &
                         1.0e-12_dp*electron_in, 'electron target must add the replaced electrons to the inflow')
    call assert_close_dp(-result%species(3)%escaped_particle_current_a/(qe*area), &
                         outward - plane%emitted_reflected_flux_m2_s, 1.0e-12_dp*outward, &
                         'PE escape target must remove both escaping and replaced outward electrons')
    call assert_equal_i32(result%replaced_return_species, 1_i32, 'replaced electrons enter as the ambient electrons')
    call assert_true(all(result%replaced_return_energy_edges_ev == edges) .and. &
                     all(result%replaced_return_flux_m2_s == replaced), 'replaced table must reach the contract')
    call assert_close_dp(result%outer_replaced_return_flux_m2_s, sum(replaced), 0.0_dp, 'replaced flux diagnostic')
    ! 3 区分: 局所電位 phi で K <= phi - barrier は反射、それ以上は面から除く。脱出は K >= phi - min(phi, path)。
    k_refl = plane%plane_potential_v - result%species(3)%outflow_barrier_potential_v
    k_esc = plane%plane_potential_v - min(plane%plane_potential_v, result%species(1)%kinetic_path_potential_v)
    call assert_close_dp(k_refl, plane_electron_reflection_threshold_ev(plane, plane%plane_potential_v), 1.0e-12_dp, &
                         'outflow barrier must reproduce the reflection threshold')
    call assert_close_dp(k_esc, plane_electron_escape_threshold_ev(plane, plane%plane_potential_v), 1.0e-12_dp, &
                         'inflow access path must reproduce the escape threshold')
    call assert_true(k_refl < k_esc, 'B_nw must have a replaced window between reflection and escape')
    call assert_close_dp(result%species(1)%outflow_barrier_potential_v, 0.7062_dp, 0.0_dp, &
                         'reflected ambient electrons share the emitted-electron barrier')
    call assert_close_dp(result%phi_m_v, result%phi0_v, 0.0_dp, 'B_nw has no valley')
    call assert_true(trim(result%kinetic_contract) == 'fixed_reservoir_barrier_v1', 'kinetic contract name')
  end subroutine check_replaced_class_mapping

  !> 観測窓の流出スペクトルで有限箱の根を更新し、その receipt を summary.txt の書式で書いて読み戻してから再開すると、
  !! 保存した枝・面電位・目標が再構成されることを確かめる。更新は、simulator と同じく summary 用に解いた初期根を
  !! 渡して始め（解き直さない）、自分で解いた初期根と同じ receipt になることも確かめる。更新前の receipt からの
  !! 再開は、初期根（表面の解から始めた面の外部源）に戻る。
  subroutine check_refresh_checkpoint_round_trip()
    type(app_config) :: app
    type(mesh_type) :: plate
    type(sim_stats) :: receipts
    type(matching_plane_stats) :: restored, restored_initial
    type(surface_closure_contract_type) :: closure, restored_closure, initial_closure
    type(zhao_outflow_refresh_type) :: refresh, resumed, solved, resumed_initial
    type(surface_current_model_result_type) :: initial_model
    type(fixed_reservoir_matching_iteration) :: initial_outer
    type(fixed_reservoir_matching_conditions) :: initial_plane
    type(sim_stats) :: solved_receipts
    type(surface_closure_contract_type) :: solved_closure
    type(mpi_context) :: mpi
    real(dp) :: moments(4 + outflow_spectrum_bins, 3, 1), emission_charge(3), closed(3), unclosed(3)
    real(dp) :: edges(outflow_spectrum_bins + 1), spectrum(outflow_spectrum_bins), raw_out, initial_phi
    integer :: k
    logical :: refreshed

    call configure_fixture(plate, app, 'finite_column', 1_i32)
    receipts = sim_stats()
    call evaluate_surface_current_model(app, initial_model, fixed_outer=initial_outer, plane_height_m=plane_height(app, plate))
    call refresh%initialize(app, plate, receipts%matching_plane, closure, initial_model=initial_model, &
                            initial_fixed_outer=initial_outer)
    call assert_true(trim(receipts%matching_plane%outer_branch) == 'B', 'initial receipt must record the branch')
    solved_receipts = sim_stats()
    call solved%initialize(app, plate, solved_receipts%matching_plane, solved_closure)
    call assert_close_dp(receipts%matching_plane%phi_v, solved_receipts%matching_plane%phi_v, 0.0_dp, &
                         'a reused initial root must equal the root the refresh solves itself')
    call assert_close_dp(closure%species(3)%escaped_particle_current_a, solved_closure%species(3)%escaped_particle_current_a, &
                         0.0_dp, 'a reused initial root must give the same targets')
    initial_phi = receipts%matching_plane%phi_v
    initial_plane = initial_outer%conditions()
    call assert_close_dp(receipts%matching_plane%photoelectron_outward_flux_m2_s, &
                         initial_plane%emitted_outward_flux_m2_s, 0.0_dp, &
                         'initial receipt must record the plane source of the outer root')
    call summary_round_trip(receipts%matching_plane, restored_initial)
    call resumed_initial%initialize(app, plate, restored_initial, initial_closure)
    call assert_close_dp(restored_initial%phi_v, initial_phi, 0.0_dp, 'restart before a refresh must restore the initial root')
    call assert_close_dp(initial_closure%species(3)%escaped_particle_current_a, closure%species(3)%escaped_particle_current_a, &
                         0.0_dp, 'restart before a refresh must restore the initial targets')
    edges = outflow_spectrum_edges_ev()
    do k = 1, outflow_spectrum_bins
      spectrum(k) = exp(-edges(k)/2.0_dp) - exp(-edges(k + 1)/2.0_dp)
    end do
    moments = 0.0_dp
    raw_out = 100.0_dp
    moments(1, 3, 1) = raw_out
    moments(2, 3, 1) = raw_out*2.0_dp*qe
    moments(5:, 3, 1) = raw_out*spectrum
    emission_charge = 0.0_dp
    emission_charge(3) = 1.25_dp*raw_out*qe
    closed = 0.0_dp
    unclosed = 0.0_dp
    call refresh%commit_batch(app, plate, mpi, moments, emission_charge, closed, unclosed, 1_i32, &
                              receipts%matching_plane, closure, refreshed)
    call assert_true(refreshed, 'a full window must refresh the fixed-reservoir root')
    call assert_equal_i32(receipts%matching_plane%iterations, 2_i32, 'accepted solves after one refresh')
    call assert_true(receipts%matching_plane%phi_v < initial_phi, 'a weaker, cooler outflow must lower phi0')
    call assert_close_dp(receipts%matching_plane%photoelectron_return_flux_m2_s + &
                         receipts%matching_plane%photoelectron_escape_flux_m2_s, &
                         receipts%matching_plane%photoelectron_outward_flux_m2_s, &
                         1.0e-12_dp*receipts%matching_plane%photoelectron_outward_flux_m2_s, 'receipt partition')

    call summary_round_trip(receipts%matching_plane, restored)
    call assert_true(restored%outer_branch == receipts%matching_plane%outer_branch, 'summary must keep the branch')
    call resumed%initialize(app, plate, restored, restored_closure)
    call assert_close_dp(restored%phi_v, receipts%matching_plane%phi_v, 1.0e-6_dp, 'restart must reproduce phi0')
    call assert_equal_i32(restored%iterations, receipts%matching_plane%iterations, 'restart keeps the solve count')
    call assert_close_dp(restored_closure%species(3)%escaped_particle_current_a, closure%species(3)%escaped_particle_current_a, &
                         1.0e-6_dp*abs(closure%species(3)%escaped_particle_current_a), 'restart reproduces the PE target')
    call assert_close_dp(restored_closure%top_field_v_m, closure%top_field_v_m, 1.0e-6_dp*abs(closure%top_field_v_m), &
                         'restart reproduces the top field')
  end subroutine check_refresh_checkpoint_round_trip

  !> 日周の太陽では、太陽風の法線成分（遠方リザーバーの電子 drift とイオンの入口速度）が更新のたびに変わる。
  !! 太陽を有効にした更新は今の設定のリザーバーで根を解き直し、同じ流出で直接解いた根と一致する。太陽のない
  !! 更新は開始時のリザーバーのまま放出源だけを替えるので、別の根になる。
  subroutine check_refresh_follows_the_sun()
    type(app_config) :: app, noon
    type(mesh_type) :: plate
    type(sim_stats) :: fixed_receipts, sun_receipts
    type(surface_closure_contract_type) :: fixed_closure, sun_closure
    type(zhao_outflow_refresh_type) :: fixed_upstream, following
    type(surface_current_model_result_type) :: direct
    type(fixed_reservoir_matching_iteration) :: direct_outer
    type(irradiation_cell_contract_type) :: cell
    type(mpi_context) :: mpi
    real(dp) :: moments(4 + outflow_spectrum_bins, 3, 1), emission_charge(3), closed(3), unclosed(3)
    real(dp) :: edges(outflow_spectrum_bins + 1), spectrum(outflow_spectrum_bins), raw_out
    integer(i32) :: status
    character(len=512) :: message
    integer :: k
    logical :: refreshed, success

    call configure_fixture(plate, app, 'finite_column', 1_i32)
    fixed_receipts = sim_stats()
    call fixed_upstream%initialize(app, plate, fixed_receipts%matching_plane, fixed_closure)
    app%sun%model = 'diurnal'
    sun_receipts = sim_stats()
    call following%initialize(app, plate, sun_receipts%matching_plane, sun_closure)
    call assert_close_dp(sun_receipts%matching_plane%phi_v, fixed_receipts%matching_plane%phi_v, 0.0_dp, &
                         'the sun does not change the initial root at the same upstream')
    call assert_true(trim(sun_receipts%matching_plane%outer_branch) == 'B', 'the initial root is B')
    ! 太陽が高くなり、太陽風の法線成分（電子 drift とイオンの入口速度）が増えた設定。
    noon = app
    noon%particle_species(1)%drift_velocity(3) = -0.5_dp*inward_speed
    noon%particle_species(2)%drift_velocity(3) = -1.5_dp*inward_speed
    edges = outflow_spectrum_edges_ev()
    do k = 1, outflow_spectrum_bins
      spectrum(k) = exp(-edges(k)/2.0_dp) - exp(-edges(k + 1)/2.0_dp)
    end do
    moments = 0.0_dp
    raw_out = 100.0_dp
    moments(1, 3, 1) = raw_out
    moments(2, 3, 1) = raw_out*2.0_dp*qe
    moments(5:, 3, 1) = raw_out*spectrum
    emission_charge = 0.0_dp
    emission_charge(3) = 1.25_dp*raw_out*qe
    closed = 0.0_dp
    unclosed = 0.0_dp
    call following%commit_batch(noon, plate, mpi, moments, emission_charge, closed, unclosed, 1_i32, &
                                sun_receipts%matching_plane, sun_closure, refreshed)
    call assert_true(refreshed, 'the refresh under the sun must find a root')
    noon%sun%model = 'fixed'
    call fixed_upstream%commit_batch(noon, plate, mpi, moments, emission_charge, closed, unclosed, 1_i32, &
                                     fixed_receipts%matching_plane, fixed_closure, refreshed)
    call assert_true(refreshed, 'the refresh without the sun must find a root')
    call assert_close_dp(sun_receipts%matching_plane%photoelectron_outward_flux_m2_s, &
                         fixed_receipts%matching_plane%photoelectron_outward_flux_m2_s, 0.0_dp, &
                         'both refreshes see the same outflow')
    ! 同じ流出を今のリザーバーで、前回の枝 B から直接解いた根。
    call resolve_irradiation_cell_contract(noon, cell, status, message)
    call solve_fixed_outflow_closure(noon, sun_receipts%matching_plane%photoelectron_outward_flux_m2_s, &
                                     sun_receipts%matching_plane%photoelectron_mean_normal_energy_ev, 'B', direct, &
                                     success, message, sun_receipts%matching_plane%photoelectron_spectrum_m2_s, cell, &
                                     direct_outer)
    call assert_true(success, 'direct solve with the current upstream')
    call assert_true(trim(sun_receipts%matching_plane%outer_branch) == trim(direct%outer_branch), &
                     'the refresh under the sun takes the branch of the current upstream')
    call assert_close_dp(sun_receipts%matching_plane%phi_v, direct%phi0_v, 1.0e-12_dp*abs(direct%phi0_v), &
                         'the refresh under the sun solves with the current upstream')
    call assert_true(abs(fixed_receipts%matching_plane%phi_v - direct%phi0_v) > 1.0e-2_dp, &
                     'without the sun the refresh keeps the initial upstream')
  end subroutine check_refresh_follows_the_sun

  !> receipt を summary.txt の書式で書き、読み戻す。
  subroutine summary_round_trip(receipt, restored)
    type(matching_plane_stats), intent(in) :: receipt
    type(matching_plane_stats), intent(out) :: restored
    integer :: unit, ios, eq
    logical :: found(matching_plane_summary_key_count)
    character(len=8192) :: line

    open (newunit=unit, file=summary_path, status='replace', action='write')
    call write_matching_plane_summary(unit, receipt)
    close (unit)
    restored = matching_plane_stats()
    found = .false.
    open (newunit=unit, file=summary_path, status='old', action='read')
    do
      read (unit, '(a)', iostat=ios) line
      if (ios /= 0) exit
      eq = index(line, '=')
      call read_matching_plane_summary_key(line(:eq - 1), adjustl(line(eq + 1:)), restored, found)
    end do
    close (unit)
    call delete_file_if_exists(summary_path)
  end subroutine summary_round_trip

  !> 表面（mesh の最上点）から z-high までの高さ [m]。
  real(dp) function plane_height(app, fixture_mesh) result(height)
    type(app_config), intent(in) :: app
    type(mesh_type), intent(in) :: fixture_mesh
    type(irradiation_cell_contract_type) :: cell
    integer(i32) :: status
    character(len=256) :: message

    call resolve_irradiation_cell_contract(app, cell, status, message)
    height = cell%wall_height_above_mesh(fixture_mesh)
  end function plane_height

  !> 太陽風の電子・イオンと z-high からの光電子を持つ平板の周期セル。外部シースは固定入射モデル。
  subroutine configure_fixture(fixture_mesh, fixture_cfg, closure, refresh_batches)
    type(mesh_type), intent(out) :: fixture_mesh
    type(app_config), intent(out) :: fixture_cfg
    character(len=*), intent(in) :: closure
    integer(i32), intent(in) :: refresh_batches
    real(dp) :: v0(3, 2), v1(3, 2), v2(3, 2)
    integer :: s

    v0(:, 1) = [0.0_dp, 0.0_dp, 2.0e-6_dp]
    v1(:, 1) = [cell_width, 0.0_dp, 2.0e-6_dp]
    v2(:, 1) = [0.0_dp, cell_width, 2.0e-6_dp]
    v0(:, 2) = [cell_width, 0.0_dp, 2.0e-6_dp]
    v1(:, 2) = [cell_width, cell_width, 2.0e-6_dp]
    v2(:, 2) = [0.0_dp, cell_width, 2.0e-6_dp]
    call init_mesh(fixture_mesh, v0, v1, v2, q0=[0.0_dp, 0.0_dp])
    call default_app_config(fixture_cfg)
    fixture_cfg%sim%batch_count = 2_i32
    fixture_cfg%sim%batch_duration = 1.0e-3_dp
    fixture_cfg%sim%field_bc_mode = 'periodic2'
    fixture_cfg%sim%use_box = .true.
    fixture_cfg%sim%box_min = [0.0_dp, 0.0_dp, 0.0_dp]
    fixture_cfg%sim%box_max = [cell_width, cell_width, box_height]
    fixture_cfg%sim%bc_low = [bc_periodic, bc_periodic, bc_open]
    fixture_cfg%sim%bc_high = [bc_periodic, bc_periodic, bc_open]
    fixture_cfg%surface_current%model = 'fixed_reservoir'
    fixture_cfg%surface_current%fixed_reservoir_closure = closure
    if (closure == 'finite_column') fixture_cfg%surface_current%fixed_reservoir_height_m = 50.0_dp
    fixture_cfg%surface_current%electron_species = 'electron'
    fixture_cfg%surface_current%ion_species = 'ion'
    fixture_cfg%surface_current%photoelectron_species = 'photoelectron'
    fixture_cfg%surface_current%solar_elevation_deg = 60.0_dp
    fixture_cfg%surface_current%photoelectron_ref_density_m3 = 64.0e6_dp
    fixture_cfg%surface_current%outflow_refresh_batches = refresh_batches
    fixture_cfg%surface_current%include_reflected_electrons = .false.
    fixture_cfg%n_particle_species = 3_i32
    do s = 1, 3
      fixture_cfg%particle_species(s) = species_from_defaults()
      fixture_cfg%particle_species(s)%surface_charge_closure = 'fixed_current'
      fixture_cfg%particle_species(s)%drift_velocity = 0.0_dp
    end do
    fixture_cfg%particle_species(1)%species_key = 'electron'
    fixture_cfg%particle_species(1)%q_particle = -qe
    fixture_cfg%particle_species(1)%m_particle = 9.1093837015e-31_dp
    fixture_cfg%particle_species(1)%temperature_k = 12.0_dp*kelvin_per_ev
    fixture_cfg%particle_species(2)%species_key = 'ion'
    fixture_cfg%particle_species(2)%q_particle = qe
    fixture_cfg%particle_species(2)%m_particle = 1.67262192369e-27_dp
    fixture_cfg%particle_species(2)%temperature_k = 0.1_dp*kelvin_per_ev
    fixture_cfg%particle_species(2)%drift_velocity(3) = -inward_speed
    do s = 1, 2
      fixture_cfg%particle_species(s)%source_mode = 'volume_seed'
      fixture_cfg%particle_species(s)%npcls_per_step = 0_i32
      fixture_cfg%particle_species(s)%boundary_inflow_high(3) = particle_inflow_reservoir
      fixture_cfg%particle_species(s)%number_density_m3 = 8.7e6_dp
    end do
    fixture_cfg%particle_species(3)%species_key = 'photoelectron'
    fixture_cfg%particle_species(3)%source_mode = 'photo_raycast'
    fixture_cfg%particle_species(3)%q_particle = -qe
    fixture_cfg%particle_species(3)%m_particle = 9.1093837015e-31_dp
    fixture_cfg%particle_species(3)%temperature_k = pe_temperature_ev*kelvin_per_ev
    fixture_cfg%particle_species(3)%inject_face = 'z_high'
    fixture_cfg%particle_species(3)%deposit_opposite_charge_on_emit = .true.
  end subroutine configure_fixture

end program test_fixed_reservoir_coupling
