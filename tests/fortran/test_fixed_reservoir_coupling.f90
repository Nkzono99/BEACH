!> 固定入射モデル（sheath.closure="fixed_reservoir"）の外部根から作る固定電流 closure と z-high の写像、
!! 観測流出による更新と checkpoint の往復を、sheath-model の実装に頼らない量（BEACH の流入束、半 Maxwell 放出の
!! 脱出割合、表面電荷の収支、sheath-model の公開しきい値関数）で検証する。
program test_fixed_reservoir_coupling
  use bem_kinds, only: dp, i32
  use bem_constants, only: qe, kelvin_per_ev
  use bem_types, only: mesh_type, sim_stats, matching_plane_stats, bc_open, bc_periodic
  use bem_mesh, only: init_mesh
  use bem_app_config, only: app_config, default_app_config, species_from_defaults, particle_inflow_reservoir
  use bem_irradiation_cell_contract, only: irradiation_cell_contract_type, resolve_irradiation_cell_contract
  use bem_surface_current_model, only: surface_current_model_result_type, evaluate_surface_current_model, &
                                       fixed_reservoir_closure
  use bem_surface_closure_contract, only: surface_closure_contract_type
  use bem_zhao_outflow_refresh, only: zhao_outflow_refresh_type
  use bem_matching_plane_summary, only: write_matching_plane_summary, read_matching_plane_summary_key, &
                                        matching_plane_summary_key_count
  use bem_injection, only: compute_inflow_flux_from_drifting_maxwellian
  use bem_mpi, only: mpi_context
  use bem_outflow_spectrum, only: outflow_spectrum_bins, outflow_spectrum_edges_ev
  use sheath_model, only: fixed_reservoir_matching_conditions, fixed_reservoir_matching_iteration, maxwellian_electrons, &
                          plane_electron_reflection_threshold_ev, plane_electron_escape_threshold_ev
  use test_support, only: test_init, test_begin, test_end, test_summary, assert_true, assert_equal_i32, &
                          assert_close_dp, delete_file_if_exists
  implicit none

  real(dp), parameter :: cell_width = 1.0e-4_dp
  real(dp), parameter :: box_height = 1.0e-3_dp
  real(dp), parameter :: inward_speed = 4.0529988897e5_dp
  real(dp), parameter :: pe_temperature_ev = 2.2_dp
  character(len=*), parameter :: summary_path = 'test_fixed_reservoir_coupling_summary_tmp.txt'

  call test_init(4)

  call test_begin('finite_column_monotone_root_closes_the_surface_budget')
  call check_finite_column_root(0.0_dp, 'B')
  call test_end()

  call test_begin('finite_column_valley_root_maps_the_access_potential')
  call check_finite_column_root(inward_speed, 'A')
  call test_end()

  call test_begin('presheath_replaced_class_maps_to_injection_and_targets')
  call check_replaced_class_mapping()
  call test_end()

  call test_begin('outflow_refresh_survives_the_summary_checkpoint')
  call check_refresh_checkpoint_round_trip()
  call test_end()

  call test_summary()

contains

  !> 有限箱の零電流根の closure。種別目標の和（表面へ置く電荷）が 0、目標の符号、上流電子の吸収目標が BEACH の
  !! drifting Maxwell 流入束（access 電位で切った裾）に一致すること、PE の脱出目標が半 Maxwell 放出の裾
  !! exp(-(phi0 - phi_path)/T_pe) であること、流入写像が設定の電子密度をそのまま使うことを確かめる。
  subroutine check_finite_column_root(electron_drift, expected_branch)
    real(dp), intent(in) :: electron_drift
    character(len=*), intent(in) :: expected_branch
    type(app_config) :: app
    type(mesh_type) :: plate
    type(surface_current_model_result_type) :: result
    type(fixed_reservoir_matching_iteration) :: outer
    type(fixed_reservoir_matching_conditions) :: root
    real(dp) :: area, access_ev, vmin, inflow, emission_flux, escape_fraction, net, scale
    integer :: s

    call configure_fixture(plate, app, 'finite_column', 0_i32)
    app%particle_species(1)%drift_velocity(3) = -electron_drift
    call evaluate_surface_current_model(app, result, fixed_outer=outer)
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
    emission_flux = result%photoelectron_emission_current_density_a_m2/qe
    escape_fraction = exp(-(result%phi0_v - min(result%phi0_v, result%species(3)%outflow_barrier_potential_v))/ &
                          pe_temperature_ev)
    call assert_close_dp(-result%species(3)%escaped_particle_current_a/(qe*area), emission_flux*escape_fraction, &
                         1.0e-6_dp*emission_flux, 'PE escape target must be the half-Maxwellian tail above the barrier')
    call assert_close_dp(result%species(1)%outflow_barrier_potential_v, result%species(1)%kinetic_path_potential_v, &
                         0.0_dp, 'finite column has no replaced class: barrier equals the path minimum')
    call assert_equal_i32(result%replaced_return_species, 0_i32, 'finite column must not inject replaced electrons')
  end subroutine check_finite_column_root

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
  !! 渡して始め（解き直さない）、自分で解いた初期根と同じ receipt になることも確かめる。
  subroutine check_refresh_checkpoint_round_trip()
    type(app_config) :: app
    type(mesh_type) :: plate
    type(sim_stats) :: receipts
    type(matching_plane_stats) :: restored
    type(surface_closure_contract_type) :: closure, restored_closure
    type(zhao_outflow_refresh_type) :: refresh, resumed, solved
    type(surface_current_model_result_type) :: initial_model
    type(fixed_reservoir_matching_iteration) :: initial_outer
    type(sim_stats) :: solved_receipts
    type(surface_closure_contract_type) :: solved_closure
    type(mpi_context) :: mpi
    real(dp) :: moments(4 + outflow_spectrum_bins, 3, 1), emission_charge(3), closed(3), unclosed(3)
    real(dp) :: edges(outflow_spectrum_bins + 1), spectrum(outflow_spectrum_bins), raw_out, initial_phi
    integer :: k, unit, ios, eq
    logical :: refreshed, found(matching_plane_summary_key_count)
    character(len=8192) :: line

    call configure_fixture(plate, app, 'finite_column', 1_i32)
    receipts = sim_stats()
    call evaluate_surface_current_model(app, initial_model, fixed_outer=initial_outer)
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

    open (newunit=unit, file=summary_path, status='replace', action='write')
    call write_matching_plane_summary(unit, receipts%matching_plane)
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
    call assert_true(restored%outer_branch == receipts%matching_plane%outer_branch, 'summary must keep the branch')
    call resumed%initialize(app, plate, restored, restored_closure)
    call assert_close_dp(restored%phi_v, receipts%matching_plane%phi_v, 1.0e-6_dp, 'restart must reproduce phi0')
    call assert_equal_i32(restored%iterations, receipts%matching_plane%iterations, 'restart keeps the solve count')
    call assert_close_dp(restored_closure%species(3)%escaped_particle_current_a, closure%species(3)%escaped_particle_current_a, &
                         1.0e-6_dp*abs(closure%species(3)%escaped_particle_current_a), 'restart reproduces the PE target')
    call assert_close_dp(restored_closure%top_field_v_m, closure%top_field_v_m, 1.0e-6_dp*abs(closure%top_field_v_m), &
                         'restart reproduces the top field')
  end subroutine check_refresh_checkpoint_round_trip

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
