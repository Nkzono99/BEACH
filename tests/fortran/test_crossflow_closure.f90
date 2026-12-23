!> 横流れモデル（sheath.closure="fixed_reservoir" の閉じ方 crossflow・crossflow_linear）の外部根から作る closure と
!! z-high の写像を検証する。根は sheath-model の計算例（太陽風 20 cm^-3・12 eV・400 km/s、イオン 10 eV、
!! 放出 2.2 eV・36 uA/m^2）の公開値と、合否は BEACH 側で独立に求まる量（イオンの入射束 n u、半 Maxwell 放出の
!! 脱出割合、表面電荷の収支、端の分布の表から数えた注入粒子数）で確かめる。
!! 横流れモデルの根は debug build で 1 回に数秒〜10 秒かかるので、この target は L2（make test-l2）に置く。
!! 根を解かない注入 layout の検査は test_reservoir_injection（L1）にある。
program test_crossflow_closure
  use bem_kinds, only: dp, i32
  use bem_constants, only: qe, kelvin_per_ev, pi
  use bem_types, only: mesh_type, sim_stats, matching_plane_stats, injection_state, bc_open, bc_periodic
  use bem_mesh, only: init_mesh
  use bem_app_config, only: app_config, default_app_config, species_from_defaults, particle_inflow_reservoir
  use bem_app_config_runtime, only: particle_source_plan_type, build_particle_source_plan, &
                                    batch_injection_layout_type, build_batch_injection_layout, make_boundary_inflow_spec, &
                                    generate_batch_slot, slot_kind_exterior_inflow, compute_face_average_potential
  use bem_app_config_types, only: particle_species_spec
  use bem_electrostatic_snapshot, only: electrostatic_snapshot_type
  use bem_irradiation_cell_contract, only: irradiation_cell_contract_type, resolve_irradiation_cell_contract
  use bem_surface_current_model, only: surface_current_model_result_type, evaluate_surface_current_model, &
                                       solve_fixed_outflow_closure
  use bem_surface_closure_contract, only: surface_closure_contract_type
  use bem_zhao_outflow_refresh, only: zhao_outflow_refresh_type
  use bem_matching_plane_summary, only: write_matching_plane_summary, read_matching_plane_summary_key, &
                                        matching_plane_summary_key_count
  use bem_mpi, only: mpi_context
  use bem_outflow_spectrum, only: outflow_spectrum_bins, outflow_spectrum_edges_ev
  use sheath_model, only: fixed_reservoir_matching_conditions, fixed_reservoir_matching_iteration, &
                          plane_electron_inward_flux_m2_s, plane_electron_reflection_threshold_ev, &
                          plane_electron_escape_threshold_ev
  use test_support, only: test_init, test_begin, test_end, test_summary, assert_true, assert_equal_i32, &
                          assert_close_dp, delete_file_if_exists
  implicit none

  real(dp), parameter :: cell_width = 1.0e-4_dp
  !> 表面（mesh の最上点 2 um）から面までの高さを 10 um にする箱の高さ。面は表面の解とほぼ同じ電位にある。
  real(dp), parameter :: box_height = 1.2e-5_dp
  real(dp), parameter :: electron_mass = 9.1093837015e-31_dp
  real(dp), parameter :: wind_density = 20.0e6_dp, wind_speed = 4.0e5_dp
  real(dp), parameter :: pe_temperature_ev = 2.2_dp, pe_current_a_m2 = 36.0e-6_dp
  character(len=*), parameter :: summary_path = 'test_crossflow_closure_summary_tmp.txt'

  !> 計算例の crossflow の初期根。根を解く回数を抑えるため、各テストで使い回す。
  type(app_config) :: reference_app
  type(mesh_type) :: reference_plate
  type(surface_current_model_result_type) :: reference_model
  type(fixed_reservoir_matching_iteration) :: reference_outer

  call test_init(14)
  call configure_fixture(reference_plate, reference_app, 'crossflow', 1_i32)
  call evaluate_surface_current_model(reference_app, reference_model, fixed_outer=reference_outer, &
                                      plane_height_m=plane_height(reference_app, reference_plate))

  call test_begin('crossflow_root_reproduces_the_reference_solution')
  call check_crossflow_root()
  call test_end()

  call test_begin('crossflow_linear_root_reproduces_the_reference_solution')
  call check_crossflow_linear_root()
  call test_end()

  call test_begin('crossflow_injection_follows_the_edge_table')
  call check_edge_table_injection(reference_model%phi0_v)
  call check_edge_table_injection(-6.0_dp)
  call test_end()

  call test_begin('crossflow_refresh_survives_the_summary_checkpoint')
  call check_refresh_checkpoint_round_trip()
  call test_end()

  call test_begin('crossflow_type_b_resolves_two_temperature_outflow')
  call check_type_b_outflow()
  call test_end()

  call test_begin('crossflow_refresh_follows_the_diurnal_upstream')
  call check_refresh_follows_the_sun()
  call test_end()

  call test_begin('crossflow_unsolvable_upstream_keeps_the_previous_root')
  call check_unsolvable_upstream()
  call test_end()

  call test_begin('diurnal_sonic_flux_and_ion_energy')
  call check_dark_inlet()
  call test_end()

  call test_begin('diurnal_monotone_crossflow_accounts_for_turning_wind')
  call check_turning_wind()
  call test_end()
  call test_begin('twilight_valley_filters_wind_and_returns_photoelectrons')
  call check_twilight()
  call test_end()
  call test_begin('twilight_binned_outflow_refresh_keeps_valley_and_sun_scaling')
  call check_twilight_binned_refresh()
  call test_end()
  call test_begin('daytime_sun_steps_follow_the_previous_root')
  call check_daytime_steps()
  call test_end()
  call test_begin('diurnal_targets_follow_the_current_batch')
  call check_diurnal_targets()
  call test_end()
  call test_begin('crossflow_kappa_daytime_root_and_injection')
  call check_crossflow_kappa()
  call test_end()
  call test_begin('night_kappa_see_diurnal_initial_and_outflow_refresh')
  call check_night_kappa_see_refresh()
  call test_end()
  call test_summary()

contains

  subroutine check_diurnal_targets()
    type(app_config) :: cfg
    type(mesh_type) :: mesh
    type(sim_stats) :: receipts
    type(surface_closure_contract_type) :: closure
    type(zhao_outflow_refresh_type) :: refresh
    logical :: changed

    call configure_fixture(mesh, cfg, 'diurnal', 1_i32)
    cfg%sun%model = 'diurnal'
    call refresh%initialize(cfg, mesh, receipts%matching_plane, closure)
    cfg%surface_current%solar_elevation_deg = 30.0_dp
    cfg%particle_species(1:2)%drift_velocity(3) = -0.5_dp*wind_speed
    call refresh%prepare_sun(cfg, mesh, closure, changed)
    call assert_true(changed, 'update before the first illuminated batch')
    call assert_close_dp(closure%species(3)%emission_current_a, 0.5_dp*pe_current_a_m2*cell_width**2, &
                         1.0e-9_dp*pe_current_a_m2*cell_width**2, 'project the source at the current elevation')
  end subroutine check_diurnal_targets

  subroutine check_dark_inlet()
    type(app_config) :: cfg
    type(mesh_type) :: mesh
    type(surface_current_model_result_type) :: result
    type(fixed_reservoir_matching_iteration) :: outer
    type(fixed_reservoir_matching_conditions) :: edge
    real(dp) :: gain, flux
    integer :: j

    call configure_fixture(mesh, cfg, 'diurnal', 1_i32)
    cfg%surface_current%photoelectron_source_scale = 0.0_dp
    do j = 0, 1
      cfg%particle_species(1)%drift_velocity(3) = j*wind_speed
      cfg%particle_species(2)%drift_velocity(3) = j*wind_speed
      call evaluate_surface_current_model(cfg, result, fixed_outer=outer, plane_height_m=plane_height(cfg, mesh))
      edge = outer%conditions()
      call assert_true(result%kinetic_contract == 'rarefaction_sonic_v1', 'use a sonic inlet for signed dark wind')
      call assert_true(result%outer_branch == 'C' .and. result%phi0_v < edge%ion_entry_potential_v, 'negative monotone layer')
      call assert_true(.not. result%photoelectron_active, 'no photons on the dark side')
      flux = result%species(2)%rarefaction_flux_m2_s
      call assert_true(flux > 0.0_dp, 'finite flux towards the wall')
      call assert_close_dp(result%species(1)%rarefaction_flux_m2_s, flux, 1.0e-8_dp*flux, 'dark current balance')
      gain = cfg%particle_species(2)%m_particle*(result%species(2)%rarefaction_speed_m_s**2 - edge%ion_entry_speed_mps**2)/(2*qe)
      call assert_close_dp(gain, edge%ion_entry_potential_v - result%phi0_v, 1.0e-9_dp, 'energy gained from sonic edge to H')
    end do
  end subroutine check_dark_inlet

  subroutine check_turning_wind()
    type(app_config) :: cfg
    type(mesh_type) :: mesh
    type(surface_current_model_result_type) :: result
    type(fixed_reservoir_matching_iteration) :: outer
    real(dp) :: mu, emitted, current

    call configure_fixture(mesh, cfg, 'diurnal', 200_i32)
    mu = sin(10.0_dp*pi/180.0_dp)
    cfg%surface_current%solar_elevation_deg = 10.0_dp
    cfg%surface_current%include_reflected_electrons = .true.
    cfg%surface_current%photoelectron_ref_density_m3 = 4.5e-6_dp/qe/sqrt(qe*2.2_dp/(2.0_dp*pi*electron_mass))
    cfg%particle_species(1:2)%number_density_m3 = 15.0e6_dp
    cfg%particle_species(1:2)%temperature_k = 10.0_dp*kelvin_per_ev
    cfg%particle_species(1:2)%drift_velocity(3) = -400000.0_dp*mu
    cfg%particle_species(3)%temperature_k = 2.2_dp*kelvin_per_ev
    call evaluate_surface_current_model(cfg, result, fixed_outer=outer, plane_height_m=148.492424e-6_dp)
    call assert_true(result%outer_branch == 'C', 'monotone crossflow')
    emitted = result%reference_area_m2*4.5e-6_dp*mu
    call assert_close_dp(result%species(3)%emission_current_a, emitted, emitted*1e-9_dp, 'illuminated current')
    call assert_close_dp(result%species(3)%absorbed_current_a, 0.0_dp, 0.0_dp, 'no photoelectron return')
    call assert_true(result%species(1)%escaped_particle_current_a < 0.0_dp, 'wind turns below the plane')
    current = sum(result%species(1:3)%absorbed_current_a) + emitted
    call assert_close_dp(current, 0.0_dp, emitted*2e-8_dp, 'zero current including returning wind')
  end subroutine check_turning_wind

  subroutine check_twilight()
    type(app_config) :: cfg
    type(mesh_type) :: mesh
    type(surface_current_model_result_type) :: result
    type(fixed_reservoir_matching_iteration) :: outer
    type(particle_source_plan_type) :: source_plan
    type(batch_injection_layout_type) :: layout
    type(injection_state) :: state
    type(electrostatic_snapshot_type) :: snapshot
    real(dp) :: mu, emitted, barrier, x(3), v(3), w, q, m
    integer(i32) :: slot, species_idx, source_element, collision_status, bounce_count
    logical :: entered

    call configure_fixture(mesh, cfg, 'diurnal', 200_i32)
    mu = sin(2.5_dp*pi/180.0_dp)
    cfg%surface_current%solar_elevation_deg = 2.5_dp
    cfg%surface_current%photoelectron_ref_density_m3 = 4.5e-6_dp/qe/sqrt(qe*2.2_dp/(2.0_dp*pi*electron_mass))
    cfg%particle_species(1:2)%number_density_m3 = 5.0e6_dp
    cfg%particle_species(1:2)%temperature_k = 10.0_dp*kelvin_per_ev
    cfg%particle_species(1:2)%drift_velocity(3) = -400000.0_dp*mu
    call evaluate_surface_current_model(cfg, result, fixed_outer=outer, plane_height_m=148.492424e-6_dp)
    call assert_true(result%outer_branch == 'A' .and. result%kinetic_contract == 'rarefaction_sonic_v1', 'twilight valley')
    barrier = result%phi0_v - result%species(3)%outflow_barrier_potential_v
    call assert_true(barrier > 0.8_dp .and. barrier < 0.9_dp, 'twilight potential barrier')
    emitted = result%species(3)%emission_current_a
    call assert_close_dp(-result%species(3)%escaped_particle_current_a, emitted*exp(-barrier/2.2_dp), &
                         emitted*1.e-4_dp, 'photoelectrons above the barrier escape')
    call assert_close_dp(sum(result%species%absorbed_current_a) + emitted, 0.0_dp, emitted*1.e-8_dp, 'zero current')

    ! Isolate the electron inlet. All sampled electrons have crossed the minimum.
    cfg%n_particle_species = 1_i32
    cfg%particle_species(1)%has_target_macro_particles_per_batch = .true.
    cfg%particle_species(1)%target_macro_particles_per_batch = 512_i32
    allocate (state%macro_residual(1), state%boundary_macro_residual(6, 1))
    state%macro_residual = 0.0_dp
    state%boundary_macro_residual = 0.0_dp
    call build_particle_source_plan(cfg, source_plan, closure=result%surface_closure_contract_type)
    call build_batch_injection_layout(cfg, 1_i32, layout, state=state, mesh=mesh, snapshot=snapshot, source_plan=source_plan)
    call assert_equal_i32(layout%total_slots, 512_i32, 'electron samples')
    do slot = 1, layout%total_slots
      call generate_batch_slot(cfg, layout, slot, mesh, x, v, w, q, m, species_idx, source_element, entered, &
                               collision_status, bounce_count)
      call assert_true(entered .and. v(3) < 0 .and. 0.5_dp*m*v(3)**2/qe >= barrier, 'wind energy at H')
    end do
  end subroutine check_twilight

  !> 薄暮（M_n < 1 の rarefaction 閉じ方）で観測した H 面の bin 流出スペクトルから Type A（谷解）を更新し、
  !! prepare_sun でも壁の半 Maxwell 源へ戻らず観測スペクトルの太陽高度比例で Type A を保ち、C <-> A 遷移と
  !! 昼側の枝 B からの引き継ぎも通ることを確かめる。
  subroutine check_twilight_binned_refresh()
    type(app_config) :: cfg
    type(mesh_type) :: mesh
    type(sim_stats) :: receipts
    type(surface_closure_contract_type) :: closure
    type(zhao_outflow_refresh_type) :: refresh
    type(surface_current_model_result_type) :: direct
    type(fixed_reservoir_matching_iteration) :: direct_outer
    type(irradiation_cell_contract_type) :: cell
    type(mpi_context) :: mpi
    real(dp) :: moments(4 + outflow_spectrum_bins, 3, 1), emission_charge(3), closed(3), unclosed(3)
    real(dp) :: edges(outflow_spectrum_bins + 1), bins(outflow_spectrum_bins), scaled_spectrum(outflow_spectrum_bins)
    real(dp) :: mu25, mu20, raw_out, mean_e, scale
    integer(i32) :: status
    integer :: k
    character(len=512) :: message
    logical :: refreshed, changed, success

    call configure_fixture(mesh, cfg, 'diurnal', 1_i32)
    cfg%sim%box_max(3) = 2.0e-6_dp + 148.492424e-6_dp
    cfg%sun%model = 'diurnal'
    mu25 = sin(2.5_dp*pi/180.0_dp)
    cfg%surface_current%solar_elevation_deg = 2.5_dp
    cfg%surface_current%photoelectron_ref_density_m3 = 4.5e-6_dp/qe/sqrt(qe*2.2_dp/(2.0_dp*pi*electron_mass))
    cfg%particle_species(1:2)%number_density_m3 = 5.0e6_dp
    cfg%particle_species(1:2)%temperature_k = 10.0_dp*kelvin_per_ev
    cfg%particle_species(1:2)%drift_velocity(3) = -400000.0_dp*mu25

    receipts = sim_stats()
    call refresh%initialize(cfg, mesh, receipts%matching_plane, closure)
    call assert_true(trim(receipts%matching_plane%outer_branch) == 'A', 'twilight refresh starts in Type A')
    call refresh%prepare_sun(cfg, mesh, closure, changed)
    call assert_true(changed, 'prepare_sun records initial twilight projection')

    edges = outflow_spectrum_edges_ev()
    do k = 1, outflow_spectrum_bins
      bins(k) = 0.85_dp*(exp(-edges(k)/2.0_dp) - exp(-edges(k + 1)/2.0_dp)) + &
                0.15_dp*(exp(-edges(k)/4.5_dp) - exp(-edges(k + 1)/4.5_dp))
    end do
    bins = bins/sum(bins)
    mean_e = 0.85_dp*2.0_dp + 0.15_dp*4.5_dp
    raw_out = 100.0_dp
    moments = 0.0_dp
    moments(1, 3, 1) = raw_out
    moments(2, 3, 1) = raw_out*mean_e*qe
    moments(5:, 3, 1) = raw_out*bins
    emission_charge = 0.0_dp
    emission_charge(3) = raw_out*qe/0.92_dp
    closed = 0.0_dp
    unclosed = 0.0_dp

    call refresh%commit_batch(cfg, mesh, mpi, moments, emission_charge, closed, unclosed, 1_i32, &
                              receipts%matching_plane, closure, refreshed)
    call assert_true(refreshed, 'binned twilight Type A refresh must succeed')
    call assert_true(trim(receipts%matching_plane%outer_branch) == 'A', 'binned twilight refresh stays Type A')
    call assert_true(receipts%matching_plane%photoelectron_return_flux_m2_s > 0.0_dp, &
                     'Type A valley returns slower binned photoelectrons')
    call assert_close_dp(receipts%matching_plane%electron_inward_flux_m2_s, &
                         receipts%matching_plane%ion_inward_flux_m2_s + &
                         receipts%matching_plane%photoelectron_escape_flux_m2_s, &
                         1.0e-7_dp*receipts%matching_plane%electron_inward_flux_m2_s, &
                         'binned twilight Type A root maintains zero current')

    ! 太陽高度を 2.5 deg -> 2.0 deg へ下げた prepare_sun が、壁の半 Maxwell 源へ fallback せず観測スペクトルを比例縮小した根と一致する。
    mu20 = sin(2.0_dp*pi/180.0_dp)
    scale = mu20/mu25
    scaled_spectrum = scale*receipts%matching_plane%photoelectron_spectrum_m2_s
    cfg%surface_current%solar_elevation_deg = 2.0_dp
    cfg%particle_species(1:2)%drift_velocity(3) = -400000.0_dp*mu20
    call refresh%prepare_sun(cfg, mesh, closure, changed)
    call assert_true(changed, 'prepare_sun updates twilight inlet at 2.0 deg')

    call resolve_irradiation_cell_contract(cfg, cell, status, message)
    call assert_equal_i32(status, 0_i32, 'twilight cell contract')
    call solve_fixed_outflow_closure(cfg, sum(scaled_spectrum), mean_e, 'B', direct, success, message, &
                                     scaled_spectrum, cell, direct_outer)
    call assert_true(success, 'direct twilight binned solve after a daytime B branch: '//trim(message))
    call assert_true(trim(direct%outer_branch) == 'A', 'direct twilight binned solve at 2.0 deg stays Type A')
    call assert_close_dp(closure%species(3)%escaped_particle_current_a, &
                         direct%species(3)%escaped_particle_current_a, &
                         1.0e-8_dp*abs(direct%species(3)%escaped_particle_current_a), &
                         'prepare_sun uses scaled observed binned spectrum without wall fallback')

    ! 弱い流出では Type C へ移り、再び強い流出で Type A へ戻る。
    emission_charge(3) = raw_out*qe/0.05_dp
    call refresh%commit_batch(cfg, mesh, mpi, moments, emission_charge, closed, unclosed, 2_i32, &
                              receipts%matching_plane, closure, refreshed)
    call assert_true(refreshed .and. trim(receipts%matching_plane%outer_branch) == 'C', &
                     'weak binned twilight outflow switches to Type C')
    emission_charge(3) = raw_out*qe/0.95_dp
    call refresh%commit_batch(cfg, mesh, mpi, moments, emission_charge, closed, unclosed, 3_i32, &
                              receipts%matching_plane, closure, refreshed)
    call assert_true(refreshed .and. trim(receipts%matching_plane%outer_branch) == 'A', &
                     'strong binned twilight outflow switches back to Type A')
  end subroutine check_twilight_binned_refresh

  !> 昼側（crossflow）で太陽が動くたびに prepare_sun が前の batch の根から始めて得る target は、同じ外部源を最初から解いた
  !! target と一致する。小さい動きと、前の根から遠い動きの両方を確かめる。
  subroutine check_daytime_steps()
    real(dp), parameter :: elevations(5) = [59.9997_dp, 59.9_dp, 45.0_dp, 20.0_dp, 70.0_dp]
    type(app_config) :: cfg
    type(mesh_type) :: mesh
    type(sim_stats) :: receipts
    type(surface_closure_contract_type) :: closure
    type(zhao_outflow_refresh_type) :: refresh
    type(surface_current_model_result_type) :: direct
    type(fixed_reservoir_matching_iteration) :: direct_outer
    type(irradiation_cell_contract_type) :: cell
    type(mpi_context) :: mpi
    real(dp) :: moments(4 + outflow_spectrum_bins, 3, 1), emission_charge(3), none(3)
    real(dp) :: edges(outflow_spectrum_bins + 1), spectrum(outflow_spectrum_bins)
    integer(i32) :: status
    integer :: k
    character(len=512) :: message
    logical :: refreshed, changed, success

    call configure_fixture(mesh, cfg, 'diurnal', 1_i32)
    cfg%sun%model = 'diurnal'
    cfg%surface_current%photoelectron_ref_density_m3 = 4.5e-6_dp/qe/sqrt(qe*2.2_dp/(2.0_dp*pi*electron_mass))
    cfg%particle_species(1:2)%number_density_m3 = 5.0e6_dp
    cfg%particle_species(1:2)%temperature_k = 10.0_dp*kelvin_per_ev
    call place_sun(cfg, 60.0_dp)
    call refresh%initialize(cfg, mesh, receipts%matching_plane, closure)
    call resolve_irradiation_cell_contract(cfg, cell, status, message)
    call assert_equal_i32(status, 0_i32, 'daytime cell contract')
    ! 観測した流出がまだ無い間は、表面から解いた前の根を追う。
    do k = 1, 2
      call place_sun(cfg, 60.0_dp + 0.01_dp*(2 - k))
      call refresh%prepare_sun(cfg, mesh, closure, changed)
      call evaluate_surface_current_model(cfg, direct, cell, plane_height_m=cell%wall_height_above_mesh(mesh))
      call assert_same_targets(closure, direct, 'surface emission')
    end do

    edges = outflow_spectrum_edges_ev()
    spectrum = exp(-edges(:outflow_spectrum_bins)/2.0_dp) - exp(-edges(2:)/2.0_dp)
    spectrum = spectrum/sum(spectrum)
    moments = 0.0_dp
    moments(1, 3, 1) = 100.0_dp
    moments(2, 3, 1) = 100.0_dp*2.0_dp*qe
    moments(5:, 3, 1) = 100.0_dp*spectrum
    emission_charge = 0.0_dp
    emission_charge(3) = 100.0_dp*qe/0.5_dp
    none = 0.0_dp
    call refresh%commit_batch(cfg, mesh, mpi, moments, emission_charge, none, none, 1_i32, receipts%matching_plane, &
                              closure, refreshed)
    call assert_true(refreshed, 'daytime refresh with an observed spectrum')
    spectrum = receipts%matching_plane%photoelectron_spectrum_m2_s/sin(60.0_dp*pi/180.0_dp)

    do k = 1, size(elevations)
      call place_sun(cfg, elevations(k))
      call refresh%prepare_sun(cfg, mesh, closure, changed)
      call assert_true(changed, 'prepare_sun updates the daytime inlet')
      call solve_fixed_outflow_closure(cfg, sum(spectrum)*sin(elevations(k)*pi/180.0_dp), 2.0_dp, 'A', direct, success, &
                                       message, spectrum*sin(elevations(k)*pi/180.0_dp), cell, direct_outer)
      call assert_true(success, 'daytime solve without the previous root: '//trim(message))
      call assert_same_targets(closure, direct, 'observed outflow')
    end do
  end subroutine check_daytime_steps

  !> 2 つの closure の種ごとの脱出と流入の target が、根の許容差の範囲で等しいことを確かめる。
  subroutine assert_same_targets(actual, expected, label)
    class(surface_closure_contract_type), intent(in) :: actual, expected
    character(len=*), intent(in) :: label
    integer :: j

    do j = 1, size(expected%species)
      call assert_close_dp(actual%species(j)%escaped_particle_current_a, expected%species(j)%escaped_particle_current_a, &
                           1.0e-7_dp*abs(expected%species(j)%escaped_particle_current_a), label//': escape target')
      call assert_close_dp(actual%species(j)%emission_current_a, expected%species(j)%emission_current_a, &
                           1.0e-7_dp*abs(expected%species(j)%emission_current_a), label//': inflow target')
    end do
  end subroutine assert_same_targets

  !> 太陽高度と、それに応じた太陽風の法線成分を設定する。
  subroutine place_sun(cfg, elevation_deg)
    type(app_config), intent(inout) :: cfg
    real(dp), intent(in) :: elevation_deg

    cfg%surface_current%solar_elevation_deg = elevation_deg
    cfg%particle_species(1:2)%drift_velocity(3) = -400000.0_dp*sin(elevation_deg*pi/180.0_dp)
  end subroutine place_sun

  !> crossflow の初期根。sheath-model の公開値（面電位 3.912 V、面電場 8.07 V/m、経路の最低電位 -4.324 V、Type A）に
  !! 一致し、写像が横流れモデルのもの（端の分布の表で入れる、置き換えなし、外部障壁 = 経路の最低電位）で
  !! あることを確かめる。物理の合否は、イオンの目標が設定の n u、PE の脱出目標が面の外部源（半 Maxwell）のうち
  !! 経路の最低電位を越える裾、電子の目標がその 2 つの和（零電流）、表のうち面に届く分の和が電子の目標に等しいこと。
  subroutine check_crossflow_root()
    type(app_config) :: app
    type(surface_current_model_result_type) :: explicit
    type(fixed_reservoir_matching_iteration) :: outer
    type(fixed_reservoir_matching_conditions) :: root
    real(dp) :: area, net, scale, electron_in, ion_in, escape, source_flux, k_esc
    integer :: s

    associate (result => reference_model)
      call assert_true(trim(result%model) == 'fixed_reservoir', 'model name must be fixed_reservoir')
      call assert_close_dp(result%photoelectron_emission_current_density_a_m2, pe_current_a_m2, 1.0e-9_dp*pe_current_a_m2, &
                           'the fixture must emit the 36 uA/m2 of the reference case')
      call assert_true(trim(result%outer_branch) == 'A', 'reference crossflow root must be Type A, got '//result%outer_branch)
      ! 面は表面の 10 um 上で、電位は表面の解（3.912 V）から E H = 8e-5 V だけ低い。
      call assert_close_dp(result%phi0_v, 3.912_dp, 1.0e-3_dp, 'reference crossflow plane potential')
      call assert_close_dp(result%top_field_v_m, 8.07_dp, 1.0e-2_dp, 'reference crossflow plane field')
      call assert_close_dp(result%species(1)%kinetic_path_potential_v, -4.324_dp, 1.0e-3_dp, &
                           'reference crossflow path minimum (the valley)')
      call assert_close_dp(result%phi_m_v, result%species(1)%kinetic_path_potential_v, 0.0_dp, &
                           'the summary minimum potential is the path minimum')
      call assert_true(trim(result%kinetic_contract) == 'crossflow_edge_table_v1', 'kinetic contract name')
      call assert_close_dp(result%plane_gauge_potential_v, result%phi0_v, 0.0_dp, 'the plane gauge is the root potential')

      area = result%reference_area_m2
      net = 0.0_dp
      scale = 0.0_dp
      do s = 1, 3
        net = net + result%species(s)%absorbed_current_a + result%species(s)%emission_current_a
        scale = max(scale, abs(result%species(s)%absorbed_current_a), abs(result%species(s)%emission_current_a))
      end do
      call assert_close_dp(net, 0.0_dp, 1.0e-8_dp*scale, 'zero-current targets must place no net surface charge')
      electron_in = -result%species(1)%absorbed_current_a/(qe*area)
      ion_in = result%species(2)%absorbed_current_a/(qe*area)
      escape = -result%species(3)%escaped_particle_current_a/(qe*area)
      call assert_true(electron_in > 0.0_dp .and. ion_in > 0.0_dp .and. escape > 0.0_dp .and. &
                       result%species(3)%emission_current_a > 0.0_dp, 'crossflow target signs')
      call assert_close_dp(ion_in, wind_density*wind_speed, 1.0e-9_dp*ion_in, 'ion target must be the wind flux n u')
      source_flux = result%outer_photoelectron_flux_m2_s
      call assert_close_dp(source_flux, pe_current_a_m2/qe, 1.0e-4_dp*source_flux, &
                           'the plane source 10 um above the surface is the surface emission')
      call assert_close_dp(escape, source_flux*exp(-(result%phi0_v - result%species(3)%outflow_barrier_potential_v)/ &
                                                   pe_temperature_ev), 1.0e-6_dp*source_flux, &
                           'PE escape target must be the half-Maxwellian tail above the path minimum')
      call assert_close_dp(electron_in, ion_in + escape, 1.0e-7_dp*electron_in, &
                           'electron target must balance the ions and the escaping PE')

      ! 写像: 上流電子は端の分布の表で入り、置き換えはなく、外向き電子の障壁は経路の最低電位。
      call assert_equal_i32(result%exterior_inflow_species, 1_i32, 'upstream electrons enter from the edge table')
      call assert_equal_i32(result%replaced_return_species, 0_i32, 'a crossflow root has no replaced electrons')
      call assert_equal_i32(int(size(result%exterior_inflow_energy_edges_ev), i32), &
                            int(size(result%exterior_inflow_flux_m2_s), i32) + 1_i32, 'edge table shape')
      call assert_true(all(result%exterior_inflow_flux_m2_s >= 0.0_dp) .and. &
                       all(result%exterior_inflow_energy_edges_ev(2:) > &
                           result%exterior_inflow_energy_edges_ev(:size(result%exterior_inflow_flux_m2_s))), &
                       'edge table must have ascending edges and nonnegative fluxes')
      call assert_close_dp(table_flux_above(result%exterior_inflow_energy_edges_ev, result%exterior_inflow_flux_m2_s, &
                                            -min(result%phi0_v, result%species(1)%kinetic_path_potential_v)), &
                           electron_in, 1.0e-9_dp*electron_in, 'the edge table above the access energy is the electron target')
      call assert_true(sum(result%exterior_inflow_flux_m2_s) > electron_in, &
                       'the valley must turn back part of the edge distribution')
      do s = 1, 3, 2
        call assert_close_dp(result%species(s)%outflow_barrier_potential_v, result%species(1)%kinetic_path_potential_v, &
                             0.0_dp, 'outflow barrier must be the path minimum')
      end do
      root = reference_outer%conditions()
      k_esc = result%phi0_v - result%species(3)%outflow_barrier_potential_v
      call assert_close_dp(k_esc, plane_electron_escape_threshold_ev(root, result%phi0_v), 1.0e-12_dp, &
                           'outflow barrier must reproduce the escape threshold')
      call assert_close_dp(k_esc, plane_electron_reflection_threshold_ev(root, result%phi0_v), 1.0e-12_dp, &
                           'a crossflow root reflects every electron below the escape threshold')

      ! 枝を明示しても同じ根から始まる。
      app = reference_app
      app%surface_current%fixed_reservoir_branch = 'a'
      call evaluate_surface_current_model(app, explicit, fixed_outer=outer, &
                                          plane_height_m=plane_height(app, reference_plate))
      call assert_true(trim(explicit%outer_branch) == 'A', 'an explicit branch must keep that branch')
      call assert_close_dp(explicit%phi0_v, result%phi0_v, 1.0e-6_dp, 'an explicit branch must start from the same root')
    end associate
  end subroutine check_crossflow_root

  !> crossflow_linear の初期根（公開値は面電位 3.787 V、経路の最低電位 -4.511 V、Type A）と、その零電流の収支。
  subroutine check_crossflow_linear_root()
    type(app_config) :: app
    type(mesh_type) :: plate
    type(surface_current_model_result_type) :: result
    type(fixed_reservoir_matching_iteration) :: outer
    real(dp) :: area, electron_in, ion_in, escape

    call configure_fixture(plate, app, 'crossflow_linear', 0_i32)
    call evaluate_surface_current_model(app, result, fixed_outer=outer, plane_height_m=plane_height(app, plate))
    call assert_true(trim(result%outer_branch) == 'A', 'reference crossflow_linear root must be Type A')
    call assert_close_dp(result%phi0_v, 3.787_dp, 1.0e-3_dp, 'reference crossflow_linear plane potential')
    call assert_close_dp(result%species(1)%kinetic_path_potential_v, -4.511_dp, 1.0e-3_dp, &
                         'reference crossflow_linear path minimum')
    call assert_true(trim(result%kinetic_contract) == 'crossflow_edge_table_v1', 'kinetic contract name')
    call assert_equal_i32(result%exterior_inflow_species, 1_i32, 'upstream electrons enter from the edge table')
    area = result%reference_area_m2
    electron_in = -result%species(1)%absorbed_current_a/(qe*area)
    ion_in = result%species(2)%absorbed_current_a/(qe*area)
    escape = -result%species(3)%escaped_particle_current_a/(qe*area)
    call assert_close_dp(ion_in, wind_density*wind_speed, 1.0e-9_dp*ion_in, 'ion target must be the wind flux n u')
    call assert_close_dp(escape, result%outer_photoelectron_flux_m2_s* &
                         exp(-(result%phi0_v - result%species(3)%outflow_barrier_potential_v)/pe_temperature_ev), &
                         1.0e-6_dp*result%outer_photoelectron_flux_m2_s, &
                         'PE escape target must be the half-Maxwellian tail above the path minimum')
    call assert_close_dp(electron_in, ion_in + escape, 1.0e-7_dp*electron_in, &
                         'electron target must balance the ions and the escaping PE')
    call assert_close_dp(table_flux_above(result%exterior_inflow_energy_edges_ev, result%exterior_inflow_flux_m2_s, &
                                          -min(result%phi0_v, result%species(1)%kinetic_path_potential_v)), &
                         electron_in, 1.0e-9_dp*electron_in, 'the edge table above the access energy is the electron target')
  end subroutine check_crossflow_linear_root

  !> 計算例の根の表を持つ closure で、z-high の面平均電位が target_potential_v の箱へ電子を注入する。上流電子は
  !! Maxwell 分布の reservoir からは入らず、表からだけ入る。バッチ平均の粒子数 × 重み / (面積 × バッチ幅) が
  !! sheath-model の到達流束 plane_electron_inward_flux_m2_s（面電位が根の面電位なら電子の吸収目標）に一致し、
  !! 注入した電子の遠方エネルギー E = K - phi が届く下限 -min(phi, 経路の最低電位) 以上で、E の分布が表に従う。
  subroutine check_edge_table_injection(target_potential_v)
    real(dp), intent(in) :: target_potential_v
    integer(i32), parameter :: batches = 30_i32, sampled_batches = 4_i32
    real(dp), parameter :: weight = 4.0e9_dp
    type(app_config) :: cfg
    type(particle_source_plan_type) :: source_plan
    type(batch_injection_layout_type) :: layout
    type(mesh_type) :: mesh
    type(injection_state) :: state
    type(electrostatic_snapshot_type) :: snapshot
    type(surface_closure_contract_type) :: closure
    type(particle_species_spec) :: face_spec
    type(fixed_reservoir_matching_conditions) :: root
    real(dp) :: v0(3, 1), v1(3, 1), v2(3, 1), x(3), v(3), w, q, m, phi_face, energy_ev, total_count
    real(dp) :: access_ev, expected_flux, split_ev, above_split, expected_fraction, path_potential
    integer(i32) :: batch, slot, segment, local_index, species_idx, source_element, collision_status, bounce_count
    integer(i32) :: sampled, n_table
    logical :: emitted

    root = reference_outer%conditions()
    path_potential = reference_model%species(1)%kinetic_path_potential_v
    v0(:, 1) = [0.0_dp, 0.0_dp, 0.5_dp]
    v1(:, 1) = [1.0_dp, 0.0_dp, 0.5_dp]
    v2(:, 1) = [0.0_dp, 1.0_dp, 0.5_dp]
    call init_mesh(mesh, v0, v1, v2, q0=[0.0_dp])
    mesh%elem_vacuum_sign = 1_i32
    call default_app_config(cfg)
    cfg%sim%batch_count = batches
    cfg%sim%batch_duration = 1.0_dp
    cfg%sim%use_box = .true.
    cfg%sim%box_min = [0.0_dp, 0.0_dp, 0.0_dp]
    cfg%sim%box_max = [1.0_dp, 1.0_dp, 1.0_dp]
    cfg%sim%e0 = [0.0_dp, 0.0_dp, -1.0_dp]
    cfg%sim%injection_face_phi_grid_n = 2_i32
    cfg%n_particle_species = 1_i32
    cfg%particle_species(1) = species_from_defaults()
    cfg%particle_species(1)%source_mode = 'volume_seed'
    cfg%particle_species(1)%npcls_per_step = 0_i32
    ! 遠方の風の Maxwell 分布。reservoir として使われれば粒子が入る値にして、使われないことを確かめる。
    cfg%particle_species(1)%number_density_m3 = wind_density
    cfg%particle_species(1)%temperature_k = 12.0_dp*kelvin_per_ev
    cfg%particle_species(1)%drift_velocity = [0.0_dp, 0.0_dp, -wind_speed]
    cfg%particle_species(1)%q_particle = -qe
    cfg%particle_species(1)%m_particle = electron_mass
    cfg%particle_species(1)%w_particle = weight
    cfg%particle_species(1)%has_w_particle = .true.
    cfg%particle_species(1)%boundary_inflow_high(3) = particle_inflow_reservoir
    call make_boundary_inflow_spec(cfg%sim, cfg%particle_species(1), 6_i32, face_spec)
    ! 一様場の大きさを、z-high の面平均電位が target_potential_v になるように決める（電位は場に比例する）。
    call snapshot%init(mesh, cfg%sim, cfg%periodic2)
    call snapshot%refresh(mesh)
    call compute_face_average_potential(mesh, cfg%sim, face_spec, snapshot, phi_face)
    cfg%sim%e0(3) = -target_potential_v/phi_face
    call snapshot%init(mesh, cfg%sim, cfg%periodic2)
    call snapshot%refresh(mesh)
    call compute_face_average_potential(mesh, cfg%sim, face_spec, snapshot, phi_face)
    call assert_close_dp(phi_face, target_potential_v, 1.0e-9_dp, 'the fixture must set the face potential')

    allocate (closure%species(1))
    closure%active = .true.
    closure%kinetic_face = 6_i32
    closure%species(1)%has_inflow_kinetic_map = .true.
    closure%species(1)%kinetic_path_potential_v = path_potential
    closure%exterior_inflow_species = reference_model%exterior_inflow_species
    closure%exterior_inflow_energy_edges_ev = reference_model%exterior_inflow_energy_edges_ev
    closure%exterior_inflow_flux_m2_s = reference_model%exterior_inflow_flux_m2_s
    allocate (state%macro_residual(1), state%boundary_macro_residual(6, 1))
    state%macro_residual = 0.0_dp
    state%boundary_macro_residual = 0.0_dp
    call build_particle_source_plan(cfg, source_plan, closure=closure)

    access_ev = -min(phi_face, path_potential)
    expected_flux = plane_electron_inward_flux_m2_s(root, phi_face, 0.0_dp)
    if (target_potential_v == reference_model%phi0_v) then
      call assert_close_dp(expected_flux, -reference_model%species(1)%absorbed_current_a/ &
                           (qe*reference_model%reference_area_m2), 1.0e-9_dp*expected_flux, &
                           'at the root potential the reaching flux is the electron target')
    else
      call assert_true(access_ev > -path_potential, 'a face below the valley must raise the access energy')
    end if
    n_table = int(size(closure%exterior_inflow_flux_m2_s), i32)
    split_ev = access_ev + 12.0_dp
    expected_fraction = table_flux_above(closure%exterior_inflow_energy_edges_ev, closure%exterior_inflow_flux_m2_s, &
                                         split_ev)/expected_flux
    total_count = 0.0_dp
    above_split = 0.0_dp
    sampled = 0_i32
    do batch = 1_i32, batches
      call build_batch_injection_layout( &
        cfg, batch, layout, state=state, mesh=mesh, snapshot=snapshot, source_plan=source_plan &
        )
      call assert_equal_i32(sum(layout%boundary_global_count), 0_i32, &
                            'the Maxwellian reservoir must not inject the upstream electrons of a crossflow root')
      call assert_equal_i32(layout%total_slots, layout%exterior_count, 'only the edge-table electrons enter')
      total_count = total_count + real(layout%exterior_count, dp)
      if (batch > sampled_batches) cycle
      do slot = 1_i32, layout%total_slots
        call layout%locate_slot(slot, segment, local_index)
        call assert_true(layout%segment_kind(segment) == slot_kind_exterior_inflow, 'slot kind must be the edge table')
        call generate_batch_slot( &
          cfg, layout, slot, mesh, x, v, w, q, m, species_idx, source_element, emitted, collision_status, bounce_count &
          )
        call assert_true(emitted .and. species_idx == 1_i32 .and. v(3) < 0.0_dp .and. x(3) < 1.0_dp .and. w == weight, &
                         'edge-table electrons must enter inward through z-high as the closure species')
        energy_ev = 0.5_dp*m*v(3)**2/qe - phi_face
        call assert_true(energy_ev >= access_ev - 1.0e-9_dp .and. &
                         energy_ev <= closure%exterior_inflow_energy_edges_ev(n_table + 1_i32) + 1.0e-9_dp, &
                         'far energy must lie between the access energy and the top of the edge table')
        if (energy_ev >= split_ev) above_split = above_split + 1.0_dp
        sampled = sampled + 1_i32
      end do
    end do
    ! 期待数の端数は確率的に丸めるので、バッチ平均の標準偏差は 0.5/sqrt(batches) = 0.09 個以下（期待数は約 2000 個）。
    call assert_true(expected_flux/weight > 500.0_dp, 'the fixture must inject enough particles to resolve the flux')
    call assert_close_dp(total_count/real(batches, dp), expected_flux/weight, 0.35_dp, &
                         'mean injected count must equal the flux of the edge table reaching the face')
    ! 二項分布の標準偏差は sqrt(p (1 - p) / sampled) < 0.006。
    call assert_true(sampled > 2000_i32, 'energy distribution sample size')
    call assert_close_dp(above_split/real(sampled, dp), expected_fraction, 0.03_dp, &
                         'the share of electrons 12 eV above the access energy must follow the edge table')
  end subroutine check_edge_table_injection

  !> 観測窓の流出スペクトル（流束 9 割、温度 2.0 eV）で crossflow の根を更新する。更新後の面電位は sheath-model の
  !! 公開値（2.855 V）に近く、receipt を summary.txt の書式で書いて読み戻してから再開すると、保存した枝・面電位・
  !! 目標・面電場・端の分布の表が再構成される。更新前の receipt からの再開（初期根の解き直し）は閉じ方によらない
  !! 経路で、test_fixed_reservoir_coupling が確かめる。
  subroutine check_refresh_checkpoint_round_trip()
    type(sim_stats) :: receipts
    type(matching_plane_stats) :: restored
    type(surface_closure_contract_type) :: closure, restored_closure
    type(zhao_outflow_refresh_type) :: refresh, resumed
    type(mpi_context) :: mpi
    real(dp) :: moments(4 + outflow_spectrum_bins, 3, 1), emission_charge(3), closed(3), unclosed(3)
    real(dp) :: updated_inflow
    logical :: refreshed

    receipts = sim_stats()
    call refresh%initialize(reference_app, reference_plate, receipts%matching_plane, closure, &
                            initial_model=reference_model, initial_fixed_outer=reference_outer)
    call assert_true(trim(receipts%matching_plane%outer_branch) == 'A', 'initial receipt must record the branch')
    call assert_close_dp(receipts%matching_plane%electron_access_potential_v, &
                         reference_model%species(1)%kinetic_path_potential_v, 0.0_dp, &
                         'initial receipt must record the path minimum')
    call assert_close_dp(receipts%matching_plane%phi_v, reference_model%phi0_v, 0.0_dp, &
                         'initial receipt must record the plane potential')

    call observed_outflow(0.9_dp, 2.0_dp, moments, emission_charge)
    closed = 0.0_dp
    unclosed = 0.0_dp
    call refresh%commit_batch(reference_app, reference_plate, mpi, moments, emission_charge, closed, unclosed, 1_i32, &
                              receipts%matching_plane, closure, refreshed)
    call assert_true(refreshed, 'a full window must refresh the crossflow root')
    call assert_equal_i32(receipts%matching_plane%iterations, 2_i32, 'accepted solves after one refresh')
    call assert_true(trim(receipts%matching_plane%outer_branch) == 'A', 'the refreshed reference root stays Type A')
    ! 公開値 2.855 V は半 Maxwell 源での値。ここでは同じ源を BEACH の対数 bin のスペクトルで渡す。
    call assert_close_dp(receipts%matching_plane%phi_v, 2.855_dp, 5.0e-3_dp, 'refreshed reference plane potential')
    call assert_close_dp(receipts%matching_plane%photoelectron_outward_flux_m2_s, 0.9_dp*pe_current_a_m2/qe, &
                         1.0e-9_dp*pe_current_a_m2/qe, 'the refresh must use the observed outflow')
    call assert_close_dp(receipts%matching_plane%photoelectron_return_flux_m2_s + &
                         receipts%matching_plane%photoelectron_escape_flux_m2_s, &
                         receipts%matching_plane%photoelectron_outward_flux_m2_s, &
                         1.0e-12_dp*receipts%matching_plane%photoelectron_outward_flux_m2_s, 'receipt partition')
    call assert_equal_i32(closure%exterior_inflow_species, 1_i32, 'the refreshed closure keeps the edge table')
    updated_inflow = table_flux_above(closure%exterior_inflow_energy_edges_ev, closure%exterior_inflow_flux_m2_s, &
                                      -min(receipts%matching_plane%phi_v, closure%species(1)%kinetic_path_potential_v))
    call assert_close_dp(updated_inflow, receipts%matching_plane%electron_inward_flux_m2_s, 1.0e-9_dp*updated_inflow, &
                         'the refreshed edge table must carry the refreshed electron target')
    ! 零電流: 電子の流入 = イオン + 脱出する放出電子。
    call assert_close_dp(receipts%matching_plane%electron_inward_flux_m2_s, &
                         wind_density*wind_speed + receipts%matching_plane%photoelectron_escape_flux_m2_s, &
                         1.0e-7_dp*receipts%matching_plane%electron_inward_flux_m2_s, &
                         'the refreshed root must stay current free')

    call summary_round_trip(receipts%matching_plane, restored)
    call assert_true(restored%outer_branch == receipts%matching_plane%outer_branch, 'summary must keep the branch')
    call resumed%initialize(reference_app, reference_plate, restored, restored_closure)
    call assert_close_dp(restored%phi_v, receipts%matching_plane%phi_v, 1.0e-6_dp, 'restart must reproduce phi0')
    call assert_equal_i32(restored%iterations, receipts%matching_plane%iterations, 'restart keeps the solve count')
    call assert_close_dp(restored_closure%species(3)%escaped_particle_current_a, &
                         closure%species(3)%escaped_particle_current_a, &
                         1.0e-6_dp*abs(closure%species(3)%escaped_particle_current_a), 'restart reproduces the PE target')
    call assert_close_dp(restored_closure%species(1)%absorbed_current_a, closure%species(1)%absorbed_current_a, &
                         1.0e-6_dp*abs(closure%species(1)%absorbed_current_a), 'restart reproduces the electron target')
    call assert_close_dp(restored_closure%top_field_v_m, closure%top_field_v_m, 1.0e-6_dp*abs(closure%top_field_v_m), &
                         'restart reproduces the top field')
    call assert_close_dp(restored_closure%species(1)%kinetic_path_potential_v, &
                         closure%species(1)%kinetic_path_potential_v, 1.0e-6_dp, 'restart reproduces the path minimum')
    call assert_equal_i32(restored_closure%exterior_inflow_species, 1_i32, 'restart rebuilds the edge table')
    call assert_close_dp(table_flux_above(restored_closure%exterior_inflow_energy_edges_ev, &
                                          restored_closure%exterior_inflow_flux_m2_s, &
                                          -min(restored%phi_v, restored_closure%species(1)%kinetic_path_potential_v)), &
                         updated_inflow, 1.0e-6_dp*updated_inflow, 'restart reproduces the flux of the edge table')
  end subroutine check_refresh_checkpoint_round_trip

  !> 冷たい風の Type B。障壁が bin の途中にあっても脱出流束は両端での累積流束の間にある。
  subroutine check_type_b_outflow()
    type(app_config) :: app
    type(irradiation_cell_contract_type) :: cell
    type(surface_current_model_result_type) :: result
    type(fixed_reservoir_matching_iteration) :: outer
    type(fixed_reservoir_matching_conditions) :: root
    real(dp) :: edges(outflow_spectrum_bins + 1), tail(outflow_spectrum_bins + 1), spectrum(outflow_spectrum_bins)
    integer(i32) :: status
    integer :: k
    character(len=512) :: message
    logical :: success

    app = reference_app
    app%particle_species(1)%temperature_k = 3.5_dp*kelvin_per_ev
    call resolve_irradiation_cell_contract(app, cell, status, message)
    call assert_equal_i32(status, 0_i32, 'the test cell must resolve: '//trim(message))
    if (status /= 0_i32) return
    edges = outflow_spectrum_edges_ev()
    tail = pe_current_a_m2/qe*(0.8_dp*exp(-edges/1.6_dp) + 0.2_dp*exp(-edges/4.0_dp))
    tail(size(tail)) = 0.0_dp
    spectrum = tail(:outflow_spectrum_bins) - tail(2:)
    call solve_fixed_outflow_closure(app, pe_current_a_m2/qe, 2.08_dp, 'B', result, success, message, spectrum, cell, outer)
    call assert_true(success, 'the two-temperature spectrum must admit a Type B solution: '//trim(message))
    if (.not. success) return
    root = outer%conditions()
    call assert_true(result%outer_branch == 'B', 'the matching plane must report Type B')
    call assert_close_dp(result%phi0_v, 10.919377_dp, 5.0e-4_dp, 'the plane potential must follow the resolved spectrum')
    call assert_close_dp(root%net_current_a_m2, 0.0_dp, 1.0e-7_dp*qe*wind_density*wind_speed, 'the net current must vanish')
    k = count(edges <= plane_electron_escape_threshold_ev(root, result%phi0_v))
    call assert_true(k >= 1 .and. k <= outflow_spectrum_bins, 'the barrier must lie in the measured energy range')
    if (k < 1 .or. k > outflow_spectrum_bins) return
    call assert_true(root%emitted_escape_flux_m2_s >= tail(k + 1) .and. root%emitted_escape_flux_m2_s <= tail(k), &
                     'the escaping flux must be bounded by the tails at the bin edges')
  end subroutine check_type_b_outflow

  !> 日周の太陽では、太陽風の法線成分（電子とイオンの drift。中性・電流 0 のまま両方が変わる）が更新のたびに変わる。
  !! 太陽を有効にした更新は今の設定の風で根を解き直し、同じ流出で直接解いた根と一致する。太陽のない更新は
  !! 開始時の風のまま放出源だけを替えるので、別の根になる。
  subroutine check_refresh_follows_the_sun()
    type(app_config) :: app, low_sun
    type(sim_stats) :: fixed_receipts, sun_receipts
    type(surface_closure_contract_type) :: fixed_closure, sun_closure
    type(zhao_outflow_refresh_type) :: fixed_upstream, following
    type(surface_current_model_result_type) :: direct
    type(fixed_reservoir_matching_iteration) :: direct_outer
    type(irradiation_cell_contract_type) :: cell
    type(mpi_context) :: mpi
    real(dp) :: moments(4 + outflow_spectrum_bins, 3, 1), emission_charge(3), closed(3), unclosed(3)
    integer(i32) :: status
    character(len=512) :: message
    logical :: refreshed, success

    fixed_receipts = sim_stats()
    call fixed_upstream%initialize(reference_app, reference_plate, fixed_receipts%matching_plane, fixed_closure, &
                                   initial_model=reference_model, initial_fixed_outer=reference_outer)
    app = reference_app
    app%sun%model = 'diurnal'
    sun_receipts = sim_stats()
    call following%initialize(app, reference_plate, sun_receipts%matching_plane, sun_closure, &
                              initial_model=reference_model, initial_fixed_outer=reference_outer)
    ! 太陽が低くなり、太陽風の法線成分が半分になった設定（電子とイオンの両方）。
    low_sun = app
    low_sun%particle_species(1)%drift_velocity(3) = -0.5_dp*wind_speed
    low_sun%particle_species(2)%drift_velocity(3) = -0.5_dp*wind_speed
    call observed_outflow(0.9_dp, 2.0_dp, moments, emission_charge)
    closed = 0.0_dp
    unclosed = 0.0_dp
    call following%commit_batch(low_sun, reference_plate, mpi, moments, emission_charge, closed, unclosed, 1_i32, &
                                sun_receipts%matching_plane, sun_closure, refreshed)
    call assert_true(refreshed, 'the refresh under the sun must find a root')
    low_sun%sun%model = 'fixed'
    call fixed_upstream%commit_batch(low_sun, reference_plate, mpi, moments, emission_charge, closed, unclosed, 1_i32, &
                                     fixed_receipts%matching_plane, fixed_closure, refreshed)
    call assert_true(refreshed, 'the refresh without the sun must find a root')
    call assert_close_dp(sun_receipts%matching_plane%photoelectron_outward_flux_m2_s, &
                         fixed_receipts%matching_plane%photoelectron_outward_flux_m2_s, 0.0_dp, &
                         'both refreshes see the same outflow')
    ! 今の風のイオンの入射束は半分で、零電流の電子の流入もそれに従う。
    call assert_close_dp(sun_receipts%matching_plane%ion_inward_flux_m2_s, 0.5_dp*wind_density*wind_speed, &
                         1.0e-9_dp*wind_density*wind_speed, 'the refresh under the sun takes the current ion flux')
    call assert_close_dp(fixed_receipts%matching_plane%ion_inward_flux_m2_s, wind_density*wind_speed, &
                         1.0e-9_dp*wind_density*wind_speed, 'the refresh without the sun keeps the initial ion flux')
    call assert_close_dp(sun_receipts%matching_plane%electron_inward_flux_m2_s, &
                         sun_receipts%matching_plane%ion_inward_flux_m2_s + &
                         sun_receipts%matching_plane%photoelectron_escape_flux_m2_s, &
                         1.0e-7_dp*sun_receipts%matching_plane%electron_inward_flux_m2_s, &
                         'the root under the sun must stay current free')
    ! 同じ流出を今の風で、前回の枝 A から直接解いた根。
    call resolve_irradiation_cell_contract(low_sun, cell, status, message)
    call solve_fixed_outflow_closure(low_sun, sun_receipts%matching_plane%photoelectron_outward_flux_m2_s, &
                                     sun_receipts%matching_plane%photoelectron_mean_normal_energy_ev, 'A', direct, &
                                     success, message, sun_receipts%matching_plane%photoelectron_spectrum_m2_s, cell, &
                                     direct_outer)
    call assert_true(success, 'direct solve with the current upstream: '//trim(message))
    call assert_true(trim(sun_receipts%matching_plane%outer_branch) == trim(direct%outer_branch), &
                     'the refresh under the sun takes the branch of the current upstream')
    call assert_close_dp(sun_receipts%matching_plane%phi_v, direct%phi0_v, 1.0e-12_dp*abs(direct%phi0_v), &
                         'the refresh under the sun solves with the current upstream')
    call assert_true(abs(fixed_receipts%matching_plane%phi_v - direct%phi0_v) > 1.0e-2_dp, &
                     'without the sun the refresh keeps the initial upstream')
  end subroutine check_refresh_follows_the_sun

  !> 解けない上流では根を返さず、更新は前回の外部状態を残す。横流れモデルは中性・電流 0 の風を要るので、
  !! 電子だけ drift を止めた風（電流を運ぶ）は解けない。枝を明示して根が別の枝のときも解を返さない。
  subroutine check_unsolvable_upstream()
    type(app_config) :: app, current_wind, wrong_branch
    type(sim_stats) :: receipts
    type(surface_closure_contract_type) :: closure
    type(zhao_outflow_refresh_type) :: refresh
    type(surface_current_model_result_type) :: direct
    type(fixed_reservoir_matching_iteration) :: direct_outer
    type(irradiation_cell_contract_type) :: cell
    type(mpi_context) :: mpi
    real(dp) :: moments(4 + outflow_spectrum_bins, 3, 1), emission_charge(3), closed(3), unclosed(3)
    real(dp) :: spectrum(outflow_spectrum_bins), initial_phi, initial_target, initial_table_flux
    integer(i32) :: status
    character(len=512) :: message
    logical :: refreshed, success

    app = reference_app
    app%sun%model = 'diurnal'
    receipts = sim_stats()
    call refresh%initialize(app, reference_plate, receipts%matching_plane, closure, &
                            initial_model=reference_model, initial_fixed_outer=reference_outer)
    initial_phi = receipts%matching_plane%phi_v
    initial_target = closure%species(1)%absorbed_current_a
    initial_table_flux = sum(closure%exterior_inflow_flux_m2_s)
    current_wind = app
    current_wind%particle_species(1)%drift_velocity(3) = 0.0_dp
    call observed_outflow(0.9_dp, 2.0_dp, moments, emission_charge, spectrum)
    closed = 0.0_dp
    unclosed = 0.0_dp
    call refresh%commit_batch(current_wind, reference_plate, mpi, moments, emission_charge, closed, unclosed, 1_i32, &
                              receipts%matching_plane, closure, refreshed)
    call assert_true(.not. refreshed, 'a current-carrying wind must not give a crossflow root')
    call assert_close_dp(receipts%matching_plane%phi_v, initial_phi, 0.0_dp, 'a failed refresh keeps the plane potential')
    call assert_equal_i32(receipts%matching_plane%iterations, 1_i32, 'a failed refresh is not an accepted solve')
    call assert_close_dp(closure%species(1)%absorbed_current_a, initial_target, 0.0_dp, 'a failed refresh keeps the targets')
    call assert_close_dp(sum(closure%exterior_inflow_flux_m2_s), initial_table_flux, 0.0_dp, &
                         'a failed refresh keeps the edge table')

    call resolve_irradiation_cell_contract(current_wind, cell, status, message)
    call solve_fixed_outflow_closure(current_wind, 0.9_dp*pe_current_a_m2/qe, 2.0_dp, 'A', direct, success, message, &
                                     spectrum, cell, direct_outer)
    call assert_true(.not. success, 'the direct solve must reject a current-carrying wind')
    call assert_true(index(message, 'neutral and current free') > 0, 'the rejection must name the wind: '//trim(message))

    ! 計算例の根は Type A なので、枝 c を明示すると根がない。
    wrong_branch = reference_app
    wrong_branch%surface_current%fixed_reservoir_branch = 'c'
    call solve_fixed_outflow_closure(wrong_branch, 0.9_dp*pe_current_a_m2/qe, 2.0_dp, 'C', direct, success, message, &
                                     spectrum, cell, direct_outer)
    call assert_true(.not. success, 'an explicit branch that the root does not take must not give a root')
  end subroutine check_unsolvable_upstream

  !> 表面放出のうち transmission の割合が面を抜け、流出が温度 temperature_ev の半 Maxwell 分布である観測窓の
  !! モーメント（PE の粒子数、法線エネルギー、スペクトル）と放出の反作用電荷。spectrum にはスペクトルの形を返す。
  subroutine observed_outflow(transmission, temperature_ev, moments, emission_charge, spectrum)
    real(dp), intent(in) :: transmission, temperature_ev
    real(dp), intent(out) :: moments(4 + outflow_spectrum_bins, 3, 1), emission_charge(3)
    real(dp), intent(out), optional :: spectrum(outflow_spectrum_bins)
    real(dp), parameter :: raw_out = 100.0_dp
    real(dp) :: edges(outflow_spectrum_bins + 1), bins(outflow_spectrum_bins)
    integer :: k

    edges = outflow_spectrum_edges_ev()
    do k = 1, outflow_spectrum_bins
      bins(k) = exp(-edges(k)/temperature_ev) - exp(-edges(k + 1)/temperature_ev)
    end do
    moments = 0.0_dp
    moments(1, 3, 1) = raw_out
    moments(2, 3, 1) = raw_out*temperature_ev*qe
    moments(5:, 3, 1) = raw_out*bins
    emission_charge = 0.0_dp
    emission_charge(3) = raw_out*qe/transmission
    if (present(spectrum)) spectrum = transmission*pe_current_a_m2/qe*bins/sum(bins)
  end subroutine observed_outflow

  !> 遠方エネルギーの表のうち energy_ev 以上の数流束。境界をまたぐ bin は E について一様として按分する。
  pure real(dp) function table_flux_above(edges_ev, flux_m2_s, energy_ev) result(total)
    real(dp), intent(in) :: edges_ev(:), flux_m2_s(:), energy_ev
    integer :: k

    total = 0.0_dp
    do k = 1, size(flux_m2_s)
      if (edges_ev(k + 1) <= energy_ev) cycle
      total = total + flux_m2_s(k)*(edges_ev(k + 1) - max(edges_ev(k), energy_ev))/(edges_ev(k + 1) - edges_ev(k))
    end do
  end function table_flux_above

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

  !> sheath-model の計算例の風（中性・電流 0。電子とイオンが同じ密度と内向き drift）と、z-high からの光電子
  !! （36 uA/m^2 の半 Maxwell 放出）を持つ平板の周期セル。外部シースは横流れモデル。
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
    fixture_cfg%surface_current%electron_species = 'electron'
    fixture_cfg%surface_current%ion_species = 'ion'
    fixture_cfg%surface_current%photoelectron_species = 'photoelectron'
    fixture_cfg%surface_current%solar_elevation_deg = 90.0_dp
    ! 半 Maxwell 源の数流束は n sqrt(e T / (2 pi m))。36 uA/m^2 になる Maxwell 規格化密度。
    fixture_cfg%surface_current%photoelectron_ref_density_m3 = &
      pe_current_a_m2/qe/sqrt(qe*pe_temperature_ev/(2.0_dp*pi*electron_mass))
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
    fixture_cfg%particle_species(1)%m_particle = electron_mass
    fixture_cfg%particle_species(1)%temperature_k = 12.0_dp*kelvin_per_ev
    fixture_cfg%particle_species(2)%species_key = 'ion'
    fixture_cfg%particle_species(2)%q_particle = qe
    fixture_cfg%particle_species(2)%m_particle = 1.67262192369e-27_dp
    fixture_cfg%particle_species(2)%temperature_k = 10.0_dp*kelvin_per_ev
    do s = 1, 2
      fixture_cfg%particle_species(s)%source_mode = 'volume_seed'
      fixture_cfg%particle_species(s)%npcls_per_step = 0_i32
      fixture_cfg%particle_species(s)%boundary_inflow_high(3) = particle_inflow_reservoir
      fixture_cfg%particle_species(s)%number_density_m3 = wind_density
      fixture_cfg%particle_species(s)%drift_velocity(3) = -wind_speed
    end do
    fixture_cfg%particle_species(3)%species_key = 'photoelectron'
    fixture_cfg%particle_species(3)%source_mode = 'photo_raycast'
    fixture_cfg%particle_species(3)%q_particle = -qe
    fixture_cfg%particle_species(3)%m_particle = electron_mass
    fixture_cfg%particle_species(3)%temperature_k = pe_temperature_ev*kelvin_per_ev
    fixture_cfg%particle_species(3)%inject_face = 'z_high'
    fixture_cfg%particle_species(3)%deposit_opposite_charge_on_emit = .true.
  end subroutine configure_fixture

  !> 昼側の横流れモデルで kappa=4.5 電子が解け、端の表から条件付き接線速度付きで粒子注入できることを検証する。
  subroutine check_crossflow_kappa()
    type(app_config) :: app
    type(mesh_type) :: plate
    type(surface_current_model_result_type) :: model
    type(fixed_reservoir_matching_iteration) :: outer
    type(particle_source_plan_type) :: plan
    type(batch_injection_layout_type) :: layout
    type(electrostatic_snapshot_type) :: snapshot
    type(injection_state) :: state
    real(dp) :: pos(3), vel(3), q_p, m_p, w_p, mean_et_ev
    integer(i32) :: s_idx, slot, n_elec, source_element, collision_status, bounce_count
    logical :: ok

    app = reference_app
    plate = reference_plate
    plate%elem_vacuum_sign = 1_i32
    app%particle_species(1)%has_kappa = .true.
    app%particle_species(1)%kappa = 4.5_dp
    app%particle_species(1)%has_target_macro_particles_per_batch = .true.
    app%particle_species(1)%target_macro_particles_per_batch = 400_i32
    call evaluate_surface_current_model(app, model, fixed_outer=outer, &
                                        plane_height_m=plane_height(app, plate))
    call assert_true(model%active, 'daytime kappa crossflow must solve')
    call assert_true(size(model%exterior_inflow_flux_m2_s) > 0, 'kappa crossflow must provide an edge inflow table')
    call assert_true(abs(model%phi0_v - reference_model%phi0_v) > 0.05_dp, &
                     'kappa tail must shift daytime crossflow potential relative to Maxwellian')
    app%n_particle_species = 1_i32
    app%sim%field_bc_mode = 'free'
    app%sim%solver%method = 'direct'
    app%particle_species(1)%w_particle = sum(model%exterior_inflow_flux_m2_s)*cell_width**2*app%sim%batch_duration/400.0_dp
    call snapshot%init(plate, app%sim, app%periodic2)
    call snapshot%refresh(plate)
    allocate (state%macro_residual(1), state%boundary_macro_residual(6, 1))
    state%macro_residual = 0.0_dp
    state%boundary_macro_residual = 0.0_dp
    call build_particle_source_plan(app, plan, closure=model%surface_closure_contract_type)
    call build_batch_injection_layout(app, 1_i32, layout, state=state, mesh=plate, snapshot=snapshot, &
                                      source_plan=plan)
    n_elec = 0_i32
    mean_et_ev = 0.0_dp
    do slot = 1_i32, layout%total_slots
      call generate_batch_slot(app, layout, slot, plate, pos, vel, w_p, q_p, m_p, s_idx, source_element, ok, &
                               collision_status, bounce_count)
      if (.not. ok) cycle
      n_elec = n_elec + 1_i32
      mean_et_ev = mean_et_ev + 0.5_dp*electron_mass*(vel(1)**2 + vel(2)**2)/qe
    end do
    call assert_true(n_elec > 100_i32, 'kappa crossflow must inject electrons from edge table')
    mean_et_ev = mean_et_ev/real(n_elec, dp)
    call assert_true(mean_et_ev > 10.0_dp .and. mean_et_ev < 60.0_dp, &
                     'kappa crossflow conditional tangential energy must be physically scaled')
  end subroutine check_crossflow_kappa

  !> 夜側 diurnal (rarefaction, pe_active=.false., kappa=4.5) + Whipple SEE で、初期根が Type A (-488.5 V) に立ち、
  !! secondary_electron の観測流出からの更新後も Type A に留まることを検証する。
  subroutine check_night_kappa_see_refresh()
    type(mesh_type) :: plate
    type(app_config) :: app
    type(sim_stats) :: receipts
    type(surface_closure_contract_type) :: closure
    type(zhao_outflow_refresh_type) :: refresh
    type(mpi_context) :: mpi
    real(dp) :: v0(3, 2), v1(3, 2), v2(3, 2)
    real(dp) :: moments(4 + outflow_spectrum_bins, 3, 1), emission_charge(3), closed(3), unclosed(3)
    real(dp) :: edges(outflow_spectrum_bins + 1), bins(outflow_spectrum_bins), flux_obs, raw_out, phi_init
    integer :: s, k
    logical :: refreshed

    v0(:, 1) = [0.0_dp, 0.0_dp, 2.0e-6_dp]
    v1(:, 1) = [cell_width, 0.0_dp, 2.0e-6_dp]
    v2(:, 1) = [0.0_dp, cell_width, 2.0e-6_dp]
    v0(:, 2) = [cell_width, 0.0_dp, 2.0e-6_dp]
    v1(:, 2) = [cell_width, cell_width, 2.0e-6_dp]
    v2(:, 2) = [0.0_dp, cell_width, 2.0e-6_dp]
    call init_mesh(plate, v0, v1, v2, q0=[0.0_dp, 0.0_dp])
    call default_app_config(app)
    app%sim%batch_count = 4_i32
    app%sim%batch_duration = 1.0e-3_dp
    app%sim%field_bc_mode = 'periodic2'
    app%sim%use_box = .true.
    app%sim%box_min = [0.0_dp, 0.0_dp, 0.0_dp]
    app%sim%box_max = [cell_width, cell_width, box_height]
    app%sim%bc_low = [bc_periodic, bc_periodic, bc_open]
    app%sim%bc_high = [bc_periodic, bc_periodic, bc_open]
    app%surface_current%model = 'fixed_reservoir'
    app%surface_current%fixed_reservoir_closure = 'diurnal'
    app%surface_current%fixed_reservoir_branch = 'auto'
    app%surface_current%electron_species = 'electron'
    app%surface_current%ion_species = 'ion'
    app%surface_current%photoelectron_species = ''
    app%surface_current%secondary_electron_species = 'secondary'
    app%surface_current%solar_elevation_deg = -90.0_dp
    app%surface_current%photoelectron_source_scale = 0.0_dp
    app%surface_current%outflow_refresh_batches = 1_i32
    app%surface_current%include_reflected_electrons = .false.
    app%n_particle_species = 3_i32
    do s = 1, 3
      app%particle_species(s) = species_from_defaults()
      app%particle_species(s)%drift_velocity = 0.0_dp
    end do
    app%particle_species(1)%species_key = 'electron'
    app%particle_species(1)%q_particle = -qe
    app%particle_species(1)%m_particle = electron_mass
    app%particle_species(1)%temperature_k = 12.0_dp*kelvin_per_ev
    app%particle_species(1)%has_kappa = .true.
    app%particle_species(1)%kappa = 4.5_dp
    app%particle_species(1)%number_density_m3 = 8.7e6_dp
    app%particle_species(1)%drift_velocity(3) = 4.68e5_dp
    app%particle_species(1)%boundary_inflow_high(3) = particle_inflow_reservoir
    app%particle_species(1)%surface_charge_closure = 'fixed_current'
    app%particle_species(1)%secondary_emission_enabled = .true.
    app%particle_species(1)%secondary_emission_model = 'whipple'
    app%particle_species(1)%secondary_emission_yield_max = 1.2_dp
    app%particle_species(1)%secondary_emission_energy_max_ev = 350.0_dp
    app%particle_species(1)%secondary_emission_target_idx = 3_i32
    app%particle_species(2)%species_key = 'ion'
    app%particle_species(2)%q_particle = qe
    app%particle_species(2)%m_particle = 1.67262192369e-27_dp
    app%particle_species(2)%temperature_k = 0.0_dp
    app%particle_species(2)%number_density_m3 = 8.7e6_dp
    app%particle_species(2)%drift_velocity(3) = 4.68e5_dp
    app%particle_species(2)%boundary_inflow_high(3) = particle_inflow_reservoir
    app%particle_species(2)%surface_charge_closure = 'fixed_current'
    app%particle_species(3)%species_key = 'secondary'
    app%particle_species(3)%source_mode = 'secondary_emission'
    app%particle_species(3)%q_particle = -qe
    app%particle_species(3)%m_particle = electron_mass
    app%particle_species(3)%temperature_k = 3.0_dp*kelvin_per_ev

    receipts = sim_stats()
    call refresh%initialize(app, plate, receipts%matching_plane, closure)
    call assert_true(trim(receipts%matching_plane%outer_branch) == 'A', 'diurnal night kappa SEE must initialize on Type A')
    call assert_close_dp(receipts%matching_plane%phi_v, -488.4567_dp, 0.05_dp, 'diurnal night SEE initial plane potential')
    call assert_true(closure%species(3)%has_escape_target, 'secondary electron must hold the escape target')
    phi_init = receipts%matching_plane%phi_v

    ! 観測流出（SEE による 3 eV 半 Maxwell 流出）を与えて更新しても、Type A を維持する。
    flux_obs = receipts%matching_plane%photoelectron_outward_flux_m2_s
    edges = outflow_spectrum_edges_ev()
    do k = 1, outflow_spectrum_bins
      bins(k) = exp(-edges(k)/3.0_dp) - exp(-edges(k + 1)/3.0_dp)
    end do
    raw_out = flux_obs*cell_width**2*app%sim%batch_duration
    moments = 0.0_dp
    moments(1, 3, 1) = raw_out
    moments(2, 3, 1) = raw_out*3.0_dp*qe
    moments(5:, 3, 1) = raw_out*bins/sum(bins)
    emission_charge = 0.0_dp
    emission_charge(3) = raw_out*qe
    closed = 0.0_dp
    unclosed = 0.0_dp
    call refresh%commit_batch(app, plate, mpi, moments, emission_charge, closed, unclosed, 1_i32, &
                              receipts%matching_plane, closure, refreshed)
    call assert_true(refreshed, 'night kappa SEE outflow refresh must accept')
    call assert_true(trim(receipts%matching_plane%outer_branch) == 'A', 'refreshed night kappa SEE must remain Type A')
    call assert_close_dp(receipts%matching_plane%phi_v, phi_init, 0.25_dp, &
                         'refreshed night kappa SEE potential must stay near initial root')
  end subroutine check_night_kappa_see_refresh

end program test_crossflow_closure
