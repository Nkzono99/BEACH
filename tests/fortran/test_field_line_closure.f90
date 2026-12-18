!> 斜め IMF 磁力線移流モデル（sheath.fixed_reservoir.closure="field_line"）の境界結合・注入・更新・日周対応を検証する。
program test_field_line_closure
  use bem_kinds, only: dp, i32, i64
  use bem_constants, only: qe, kelvin_per_ev, pi
  use bem_types, only: mesh_type, sim_stats, injection_state, bc_open, bc_periodic
  use bem_mesh, only: init_mesh, prepare_periodic2_collision_mesh
  use bem_app_config, only: app_config, default_app_config, species_from_defaults, particle_inflow_reservoir
  use bem_app_config_runtime, only: particle_source_plan_type, build_particle_source_plan, &
                                    batch_injection_layout_type, build_batch_injection_layout, &
                                    generate_batch_slot, slot_kind_exterior_inflow, slot_kind_reservoir_face
  use bem_electrostatic_snapshot, only: electrostatic_snapshot_type
  use bem_irradiation_cell_contract, only: irradiation_cell_contract_type, resolve_irradiation_cell_contract
  use bem_surface_current_model, only: surface_current_model_result_type, evaluate_surface_current_model
  use bem_surface_closure_contract, only: surface_closure_contract_type
  use bem_zhao_outflow_refresh, only: zhao_outflow_refresh_type
  use bem_sun_schedule, only: field_line_contact_from_hour_angle, apply_sun_schedule
  use bem_simulator, only: run_absorption_insulator
  use bem_mpi, only: mpi_context
  use bem_outflow_spectrum, only: outflow_spectrum_bins, outflow_spectrum_edges_ev
  use sheath_model, only: fixed_reservoir_matching_iteration
  use test_support, only: test_init, test_begin, test_end, test_summary, assert_true, assert_equal_i32, &
                          assert_close_dp
  implicit none

  real(dp), parameter :: cell_width = 1.0e-4_dp
  real(dp), parameter :: box_height = 1.2e-5_dp
  real(dp), parameter :: electron_mass = 9.1093837015e-31_dp
  real(dp), parameter :: proton_mass = 1.67262192369e-27_dp
  real(dp), parameter :: wind_density = 5.0e6_dp, wind_speed = 4.0e5_dp
  real(dp), parameter :: wind_te_ev = 10.0_dp
  real(dp), parameter :: pe_temperature_ev = 2.2_dp, pe_zenith_current_a_m2 = 4.5e-6_dp

  call test_init(6)

  call test_begin('field_line_0900lt_matches_crossflow_linear_and_closes_current')
  call check_0900lt_matches_crossflow_linear()
  call test_end()

  call test_begin('field_line_derived_x_r_matches_explicit_contact')
  call check_derived_x_r()
  call test_end()

  call test_begin('field_line_oblique_gyro_escape_lifts_over_1d_cutoff_and_closes_current')
  call check_oblique_gyro_escape()
  call test_end()

  call test_begin('field_line_2100lt_night_solves_type_c_and_plans_oblique_injection')
  call check_2100lt_night_and_injection()
  call test_end()

  call test_begin('field_line_outflow_refresh_and_diurnal_hour_angle_mapping')
  call check_refresh_and_diurnal_mapping()
  call test_end()

  call test_begin('field_line_2100lt_night_mini_simulation_completes_cleanly')
  call check_2100lt_night_mini_simulation()
  call test_end()

  call test_summary()

contains

  !> Parker 角 theta_B=45 deg の 09:00 LT（x_r=0, side=-1, B||n, 太陽高度 45 deg）で、
  !! field_line が crossflow_linear の面電位・谷電位・各流束と一致し、Type A 障壁反射と零電流収支を満たす。
  subroutine check_0900lt_matches_crossflow_linear()
    type(mesh_type) :: mesh
    type(app_config) :: fl_cfg, cf_cfg
    type(surface_current_model_result_type) :: fl_res, cf_res
    type(fixed_reservoir_matching_iteration) :: outer
    real(dp) :: u_norm, pe_emit_expected, electron_table_flux, budget_scale

    u_norm = wind_speed/sqrt(2.0_dp)
    call configure_fixture(mesh, fl_cfg, 'field_line', .true.)
    fl_cfg%surface_current%solar_elevation_deg = 45.0_dp
    fl_cfg%surface_current%imf_cone_angle_deg = 45.0_dp
    fl_cfg%surface_current%field_line_x_r = 0.0_dp
    fl_cfg%surface_current%has_field_line_x_r = .true.
    fl_cfg%surface_current%field_line_side = -1_i32
    fl_cfg%surface_current%field_line_transition = 'poisson'
    fl_cfg%particle_species(1:2)%drift_velocity(1) = -u_norm
    fl_cfg%particle_species(1:2)%drift_velocity(3) = -u_norm
    fl_cfg%particle_species(2)%temperature_k = 0.0_dp

    call configure_fixture(mesh, cf_cfg, 'crossflow_linear', .true.)
    cf_cfg%surface_current%solar_elevation_deg = 45.0_dp
    cf_cfg%particle_species(1:2)%drift_velocity(1) = -u_norm
    cf_cfg%particle_species(1:2)%drift_velocity(3) = -u_norm
    cf_cfg%particle_species(2)%temperature_k = 0.0_dp

    call evaluate_surface_current_model(fl_cfg, fl_res, fixed_outer=outer, plane_height_m=plane_height(fl_cfg, mesh))
    call evaluate_surface_current_model(cf_cfg, cf_res, fixed_outer=outer, plane_height_m=plane_height(cf_cfg, mesh))

    call assert_true(trim(fl_res%outer_branch) == 'A', '09:00 LT field_line must be Type A')
    call assert_true(trim(cf_res%outer_branch) == 'A', '09:00 LT crossflow_linear reference must be Type A')
    call assert_true(trim(fl_res%kinetic_contract) == 'field_line_boundary_v1', 'field_line kinetic contract')
    call assert_close_dp(fl_res%phi0_v, cf_res%phi0_v, 0.05_dp, '09:00 LT wall potential matches crossflow_linear')
    call assert_close_dp(fl_res%phi_m_v, cf_res%phi_m_v, 0.05_dp, '09:00 LT valley minimum matches crossflow_linear')
    call assert_close_dp(fl_res%ion_current_density_a_m2, cf_res%ion_current_density_a_m2, &
                         1.0e-6_dp*cf_res%ion_current_density_a_m2, '09:00 LT ion flux matches crossflow_linear')
    call assert_close_dp(fl_res%electron_current_density_a_m2, cf_res%electron_current_density_a_m2, &
                         1.0e-2_dp*abs(cf_res%electron_current_density_a_m2), &
                         '09:00 LT electron flux matches crossflow_linear')
    call assert_close_dp(fl_res%photoelectron_escape_current_density_a_m2, cf_res%photoelectron_escape_current_density_a_m2, &
                         1.0e-2_dp*cf_res%photoelectron_escape_current_density_a_m2, &
                         '09:00 LT escape flux matches crossflow_linear')

    ! Type A の谷障壁と零電流収支・端テーブル整合・斜めイオン接線速度を検証する。
    call assert_true(fl_res%phi_m_v < fl_res%phi0_v, 'Type A valley lies below wall potential')
    call assert_close_dp(fl_res%species(3)%outflow_barrier_potential_v, fl_res%phi_m_v, 1.0e-12_dp, &
                         'photoelectron outflow barrier equals valley minimum')
    call assert_equal_i32(fl_res%exterior_inflow_species, 1_i32, 'electrons enter from exterior_inflow table')
    electron_table_flux = table_flux_above(fl_res%exterior_inflow_energy_edges_ev, fl_res%exterior_inflow_flux_m2_s, &
                                           -fl_res%phi_m_v)
    call assert_close_dp(electron_table_flux, -fl_res%electron_current_density_a_m2/qe, 1.0e-8_dp*electron_table_flux, &
                         'exterior_inflow table above valley matches electron current target')
    pe_emit_expected = pe_zenith_current_a_m2*sin(45.0_dp*pi/180.0_dp)
    call assert_close_dp(fl_res%photoelectron_emission_current_density_a_m2, pe_emit_expected, &
                         1.0e-9_dp*pe_emit_expected, '09:00 LT local photoemission current')
    budget_scale = max(abs(fl_res%electron_current_density_a_m2), fl_res%ion_current_density_a_m2)
    call assert_close_dp(fl_res%net_current_density_a_m2, 0.0_dp, 1.0e-8_dp*budget_scale, '09:00 LT zero net current')
    call assert_true(fl_res%species(2)%has_inflow_tangential_velocity, 'ion stream provides oblique tangential velocity')
    call assert_close_dp(fl_res%species(2)%inflow_tangential_velocity_m_s(1), -u_norm, 1.0e-6_dp*u_norm, &
                         '09:00 LT ion tangential velocity along local East (-x)')
  end subroutine check_0900lt_matches_crossflow_linear

  !> field_line_x_r を省略したとき、solar_elevation_deg と imf_cone_angle_deg と side から導出した接点が
  !! 明示指定（x_r = 0.0 および x_r = -0.5）と一致することを確かめる。
  subroutine check_derived_x_r()
    type(mesh_type) :: mesh
    type(app_config) :: derived_cfg, explicit_cfg
    type(surface_current_model_result_type) :: derived_res, explicit_res
    type(fixed_reservoir_matching_iteration) :: outer

    call configure_fixture(mesh, derived_cfg, 'field_line', .true.)
    derived_cfg%surface_current%imf_cone_angle_deg = 45.0_dp
    derived_cfg%surface_current%field_line_side = -1_i32
    derived_cfg%surface_current%has_field_line_x_r = .false.
    derived_cfg%surface_current%solar_elevation_deg = 75.0_dp

    explicit_cfg = derived_cfg
    explicit_cfg%surface_current%field_line_x_r = -0.5_dp
    explicit_cfg%surface_current%has_field_line_x_r = .true.

    call evaluate_surface_current_model(derived_cfg, derived_res, fixed_outer=outer, &
                                        plane_height_m=plane_height(derived_cfg, mesh))
    call evaluate_surface_current_model(explicit_cfg, explicit_res, fixed_outer=outer, &
                                        plane_height_m=plane_height(explicit_cfg, mesh))
    call assert_close_dp(derived_res%phi0_v, explicit_res%phi0_v, 1.0e-10_dp, &
                         'derived x_r at alpha=75 deg matches explicit x_r=-0.5')
    call assert_close_dp(derived_res%electron_current_density_a_m2, explicit_res%electron_current_density_a_m2, &
                         1.0e-10_dp*abs(explicit_res%electron_current_density_a_m2), &
                         'derived x_r electron flux matches explicit x_r=-0.5')
  end subroutine check_derived_x_r

  !> theta_B=45 deg・斜め昼側（psi=30 deg）で field_line_gyro_escape=true と false を比べ、
  !! 3D 有限ラーモア半径のジャイロ脱出（gyro_escape_fraction）が 1D 案内中心射影（geometric_escape_fraction）
  !! を上回りつつ無磁場局所放出未満（geom < gyro < 1）に収まり、壁電位・脱出流束・零電流収支が整合すること、
  !! さらに psi=0 では gyro_escape の有無で不変であることを確かめる。
  subroutine check_oblique_gyro_escape()
    type(mesh_type) :: mesh
    type(app_config) :: cfg_off, cfg_on, cfg_morn_off, cfg_morn_on, cfg_norm_off, cfg_norm_on
    type(surface_current_model_result_type) :: res_off, res_on, morn_off, morn_on, norm_off, norm_on
    type(fixed_reservoir_matching_iteration) :: outer
    real(dp) :: scale_on

    ! 1) x_r=-0.5, side=-1（alpha=75 deg, psi=30 deg, w_geom > 0）:
    !    1D 追い越し制限（geom ~ 0.611）に対し 3D ジャイロ脱出（gyro ~ 0.767 < 1）が有効放出と壁電位を引き上げる。
    call configure_fixture(mesh, cfg_off, 'field_line', .true.)
    cfg_off%surface_current%imf_cone_angle_deg = 45.0_dp
    cfg_off%surface_current%field_line_x_r = -0.5_dp
    cfg_off%surface_current%has_field_line_x_r = .true.
    cfg_off%surface_current%field_line_side = -1_i32
    cfg_off%surface_current%solar_elevation_deg = 75.0_dp
    cfg_off%surface_current%field_line_gyro_escape = .false.

    cfg_on = cfg_off
    cfg_on%surface_current%field_line_gyro_escape = .true.

    call evaluate_surface_current_model(cfg_off, res_off, fixed_outer=outer, plane_height_m=plane_height(cfg_off, mesh))
    call evaluate_surface_current_model(cfg_on, res_on, fixed_outer=outer, plane_height_m=plane_height(cfg_on, mesh))

    call assert_true(res_on%outer_photoelectron_flux_m2_s > res_off%outer_photoelectron_flux_m2_s, &
                     'gyro_escape=true at x_r=-0.5, psi=30 deg raises effective source above 1D guiding-center cutoff')
    call assert_true(qe*res_on%outer_photoelectron_flux_m2_s < res_on%photoelectron_emission_current_density_a_m2, &
                     'gyro_escape=true effective source stays strictly below unmagnetized surface photoemission')
    call assert_true(res_on%photoelectron_escape_current_density_a_m2 > res_off%photoelectron_escape_current_density_a_m2, &
                     'gyro_escape=true at x_r=-0.5, psi=30 deg increases photoelectron escape flux')
    call assert_true(abs(res_on%photoelectron_return_current_density_a_m2) < &
                     abs(res_off%photoelectron_return_current_density_a_m2), &
                     'gyro_escape=true at x_r=-0.5, psi=30 deg reduces surface return magnitude')
    call assert_close_dp(res_on%photoelectron_emission_current_density_a_m2, &
                         res_off%photoelectron_emission_current_density_a_m2, &
                         1.0e-12_dp*res_off%photoelectron_emission_current_density_a_m2, &
                         'surface photoemission remains unchanged by gyro_escape')
    call assert_true(res_on%phi0_v > res_off%phi0_v, 'gyro_escape=true raises wall potential at x_r=-0.5, psi=30 deg')
    scale_on = max(abs(res_on%electron_current_density_a_m2), res_on%ion_current_density_a_m2)
    call assert_close_dp(res_on%net_current_density_a_m2, 0.0_dp, 1.0e-8_dp*scale_on, &
                         'gyro_escape=true at x_r=-0.5 closes zero net current')

    ! 2) x_r=+0.5, side=-1（alpha=15 deg, psi=30 deg, w_geom < 0）:
    !    1D cos(psi)=0.866 に対し 3D ジャイロ脱出（gyro ~ 0.930 < 1）でも同様に geom < gyro < 1 で零電流に閉じる。
    cfg_morn_off = cfg_off
    cfg_morn_off%surface_current%field_line_x_r = 0.5_dp
    cfg_morn_off%surface_current%solar_elevation_deg = 15.0_dp
    cfg_morn_on = cfg_morn_off
    cfg_morn_on%surface_current%field_line_gyro_escape = .true.
    call evaluate_surface_current_model(cfg_morn_off, morn_off, fixed_outer=outer, &
                                        plane_height_m=plane_height(cfg_morn_off, mesh))
    call evaluate_surface_current_model(cfg_morn_on, morn_on, fixed_outer=outer, &
                                        plane_height_m=plane_height(cfg_morn_on, mesh))
    call assert_true(morn_on%outer_photoelectron_flux_m2_s > morn_off%outer_photoelectron_flux_m2_s, &
                     'gyro_escape=true at x_r=+0.5, psi=30 deg raises effective source above cos(psi) projection')
    call assert_true(qe*morn_on%outer_photoelectron_flux_m2_s < morn_on%photoelectron_emission_current_density_a_m2, &
                     'gyro_escape=true at x_r=+0.5 stays below unmagnetized surface photoemission')
    call assert_true(morn_on%phi0_v > morn_off%phi0_v, 'gyro_escape=true raises wall potential at x_r=+0.5, psi=30 deg')
    scale_on = max(abs(morn_on%electron_current_density_a_m2), morn_on%ion_current_density_a_m2)
    call assert_close_dp(morn_on%net_current_density_a_m2, 0.0_dp, 1.0e-8_dp*scale_on, &
                         'gyro_escape=true at x_r=+0.5 closes zero net current')

    ! 3) 磁気傾角 psi=0（x_r=0, side=-1）では gyro_escape の有無で結果が変わらない。
    cfg_norm_off = cfg_off
    cfg_norm_off%surface_current%field_line_x_r = 0.0_dp
    cfg_norm_off%surface_current%solar_elevation_deg = 45.0_dp
    cfg_norm_on = cfg_norm_off
    cfg_norm_on%surface_current%field_line_gyro_escape = .true.
    call evaluate_surface_current_model(cfg_norm_off, norm_off, fixed_outer=outer, &
                                        plane_height_m=plane_height(cfg_norm_off, mesh))
    call evaluate_surface_current_model(cfg_norm_on, norm_on, fixed_outer=outer, &
                                        plane_height_m=plane_height(cfg_norm_on, mesh))
    call assert_close_dp(norm_on%phi0_v, norm_off%phi0_v, 1.0e-10_dp, &
                         'gyro_escape has no effect at psi=0 normal B')
  end subroutine check_oblique_gyro_escape

  !> theta_B=45 deg の深夜 21:00 LT（x_r=0, side=+1, transition="poisson", PE なし）で
  !! Type C（5 cm^-3, 10 eV, 400 km/s で phi0 ~ -127.3 V）が解け、target_macro_particles_per_batch で電子・イオンの両方が正しく注入される。
  subroutine check_2100lt_night_and_injection()
    type(mesh_type) :: mesh
    type(app_config) :: cfg
    type(surface_current_model_result_type) :: res
    type(fixed_reservoir_matching_iteration) :: outer
    type(particle_source_plan_type) :: source_plan
    type(batch_injection_layout_type) :: layout
    type(injection_state) :: state
    type(electrostatic_snapshot_type) :: snapshot
    real(dp) :: u_perp, budget_scale, x(3), v(3), w, q, m, ion_vx_sum, ion_vz_sum
    integer(i32) :: slot, segment, local_index, species_idx, source_element, collision_status, bounce_count
    integer(i32) :: n_elec, n_ion
    logical :: emitted

    u_perp = wind_speed/sqrt(2.0_dp)
    call configure_fixture(mesh, cfg, 'field_line', .false.)
    cfg%surface_current%imf_cone_angle_deg = 45.0_dp
    cfg%surface_current%field_line_x_r = 0.0_dp
    cfg%surface_current%has_field_line_x_r = .true.
    cfg%surface_current%field_line_side = 1_i32
    cfg%surface_current%field_line_transition = 'poisson'
    cfg%particle_species(1:2)%drift_velocity(1) = u_perp
    cfg%particle_species(1:2)%drift_velocity(3) = u_perp
    cfg%particle_species(1:2)%has_target_macro_particles_per_batch = .true.
    cfg%particle_species(1:2)%target_macro_particles_per_batch = 64_i32
    cfg%particle_species(2)%temperature_k = 0.0_dp

    call evaluate_surface_current_model(cfg, res, fixed_outer=outer, plane_height_m=plane_height(cfg, mesh))
    call assert_true(trim(res%outer_branch) == 'C', '21:00 LT deep night must be Type C')
    call assert_close_dp(res%phi0_v, -127.303_dp, 1.0_dp, '21:00 LT deep night wall potential near -127.3 V')
    call assert_close_dp(res%phi_m_v, res%phi0_v, 1.0e-12_dp, 'Type C has no valley')
    call assert_true(.not. res%photoelectron_active, 'night has no active photoelectrons')
    budget_scale = max(abs(res%electron_current_density_a_m2), res%ion_current_density_a_m2)
    call assert_close_dp(res%net_current_density_a_m2, 0.0_dp, 1.0e-8_dp*budget_scale, '21:00 LT zero net current')

    ! 面電位を phi0_v に合わせた一様電場 snapshot で注入 layout を検査する。
    cfg%sim%field_bc_mode = 'free'
    cfg%sim%solver%method = 'direct'
    cfg%sim%e0 = [0.0_dp, 0.0_dp, -res%phi0_v/box_height]
    call snapshot%init(mesh, cfg%sim, cfg%periodic2)
    call snapshot%refresh(mesh)
    allocate (state%macro_residual(2), state%boundary_macro_residual(6, 2))
    state%macro_residual = 0.0_dp
    state%boundary_macro_residual = 0.0_dp
    call build_particle_source_plan(cfg, source_plan, closure=res%surface_closure_contract_type)
    call build_batch_injection_layout(cfg, 1_i32, layout, state=state, mesh=mesh, snapshot=snapshot, source_plan=source_plan)

    call assert_equal_i32(layout%exterior_count, 64_i32, 'deep night injects target electron count from exterior table')
    call assert_equal_i32(layout%boundary_global_count(6, 2), 64_i32, 'deep night injects target ion count')
    call assert_equal_i32(layout%total_slots, 128_i32, 'deep night total injected slots')

    n_elec = 0_i32
    n_ion = 0_i32
    ion_vx_sum = 0.0_dp
    ion_vz_sum = 0.0_dp
    do slot = 1_i32, layout%total_slots
      call layout%locate_slot(slot, segment, local_index)
      call generate_batch_slot(cfg, layout, slot, mesh, x, v, w, q, m, species_idx, source_element, emitted, &
                               collision_status, bounce_count)
      call assert_true(emitted .and. v(3) < 0.0_dp .and. w > 0.0_dp, 'injected night particle enters inward')
      if (species_idx == 1_i32) then
        call assert_true(layout%segment_kind(segment) == slot_kind_exterior_inflow, 'night electrons use exterior_inflow')
        n_elec = n_elec + 1_i32
      else if (species_idx == 2_i32) then
        call assert_true(layout%segment_kind(segment) == slot_kind_reservoir_face, 'night ions use reservoir_face')
        n_ion = n_ion + 1_i32
        ion_vx_sum = ion_vx_sum + v(1)
        ion_vz_sum = ion_vz_sum + v(3)
      end if
    end do
    call assert_equal_i32(n_elec, 64_i32, 'all 64 deep-night electrons sampled')
    call assert_equal_i32(n_ion, 64_i32, 'all 64 deep-night ions sampled')
    call assert_close_dp(ion_vx_sum/64.0_dp, u_perp, 1.0e-6_dp*u_perp, '21:00 LT ion oblique tangential velocity')
    call assert_true(-ion_vz_sum/64.0_dp > sqrt(qe*wind_te_ev/proton_mass), '21:00 LT ion accelerated past c_s')
  end subroutine check_2100lt_night_and_injection

  !> outflow_refresh（昼側の透過率縮小と夜側の暗面保持）と、[particles.sun] の時角から (X_perp, side) への写像を検証する。
  subroutine check_refresh_and_diurnal_mapping()
    type(mesh_type) :: mesh
    type(app_config) :: cfg
    type(sim_stats) :: receipts
    type(surface_closure_contract_type) :: closure
    type(zhao_outflow_refresh_type) :: refresh
    type(mpi_context) :: mpi
    real(dp) :: moments(4 + outflow_spectrum_bins, 3, 1), emission_charge(3), closed(3), unclosed(3)
    real(dp) :: edges(outflow_spectrum_bins + 1), bins(outflow_spectrum_bins)
    real(dp) :: initial_phi0, x_r
    integer(i32) :: side
    integer :: k
    logical :: refreshed

    ! 時角 h -> (X_perp, side) の写像（theta_B = 45 deg）
    call field_line_contact_from_hour_angle(-45.0_dp, 45.0_dp, x_r, side)
    call assert_close_dp(x_r, 0.0_dp, 1.0e-12_dp, '09:00 LT hour_angle=-45 -> X_perp=0')
    call assert_equal_i32(side, -1_i32, '09:00 LT hour_angle=-45 -> side=-1')
    call field_line_contact_from_hour_angle(-15.0_dp, 45.0_dp, x_r, side)
    call assert_close_dp(x_r, -0.5_dp, 1.0e-12_dp, '11:00 LT hour_angle=-15 -> X_perp=-0.5')
    call assert_equal_i32(side, -1_i32, '11:00 LT hour_angle=-15 -> side=-1')
    call field_line_contact_from_hour_angle(135.0_dp, 45.0_dp, x_r, side)
    call assert_close_dp(x_r, 0.0_dp, 1.0e-12_dp, '21:00 LT hour_angle=+135 -> X_perp=0')
    call assert_equal_i32(side, 1_i32, '21:00 LT hour_angle=+135 -> side=+1')

    ! 昼側の outflow_refresh（透過率 50%）が壁電位を下げて成功する。
    call configure_fixture(mesh, cfg, 'field_line', .true.)
    cfg%surface_current%imf_cone_angle_deg = 45.0_dp
    cfg%surface_current%field_line_x_r = 0.0_dp
    cfg%surface_current%has_field_line_x_r = .true.
    cfg%surface_current%field_line_side = -1_i32
    cfg%surface_current%solar_elevation_deg = 45.0_dp
    cfg%surface_current%outflow_refresh_batches = 1_i32

    receipts = sim_stats()
    call refresh%initialize(cfg, mesh, receipts%matching_plane, closure)
    initial_phi0 = receipts%matching_plane%phi_v
    edges = outflow_spectrum_edges_ev()
    do k = 1, outflow_spectrum_bins
      bins(k) = exp(-edges(k)/pe_temperature_ev) - exp(-edges(k + 1)/pe_temperature_ev)
    end do
    bins = bins/sum(bins)
    moments = 0.0_dp
    moments(1, 3, 1) = 50.0_dp
    moments(2, 3, 1) = 50.0_dp*pe_temperature_ev*qe
    moments(5:, 3, 1) = 50.0_dp*bins
    emission_charge = 0.0_dp
    emission_charge(3) = 100.0_dp*qe
    closed = 0.0_dp
    unclosed = 0.0_dp
    call refresh%commit_batch(cfg, mesh, mpi, moments, emission_charge, closed, unclosed, 1_i32, &
                              receipts%matching_plane, closure, refreshed)
    call assert_true(refreshed, 'sunlit field_line outflow refresh must succeed')
    call assert_true(receipts%matching_plane%phi_v < initial_phi0, &
                     '50% transmission lowers sunlit field_line wall potential')

    ! apply_sun_schedule が日周時刻から field_line_x_r と side を更新する。
    cfg%sun%model = 'diurnal'
    cfg%sun%hour_angle_at_start_deg = 135.0_dp
    cfg%sun%couple_sheath = .true.
    allocate (cfg%sun%photo_species_idx(1), cfg%sun%wind_species_idx(2))
    cfg%sun%photo_species_idx = [3_i32]
    cfg%sun%wind_species_idx = [1_i32, 2_i32]
    call apply_sun_schedule(cfg, 0.0_dp)
    call assert_close_dp(cfg%surface_current%field_line_x_r, 0.0_dp, 1.0e-12_dp, &
                         'diurnal apply_sun_schedule sets 21:00 LT X_perp=0')
    call assert_equal_i32(cfg%surface_current%field_line_side, 1_i32, &
                          'diurnal apply_sun_schedule sets 21:00 LT side=+1')
    call assert_close_dp(cfg%surface_current%photoelectron_source_scale, 0.0_dp, 0.0_dp, &
                         'diurnal apply_sun_schedule switches off night photoemission')
  end subroutine check_refresh_and_diurnal_mapping

  !> 21:00 LT 深夜（theta_B=45 deg, x_r=0, side=+1, transition="poisson"）で 5 バッチの BEACH 計算を完走させる。
  subroutine check_2100lt_night_mini_simulation()
    type(mesh_type) :: mesh
    type(app_config) :: cfg
    type(sim_stats) :: stats
    type(injection_state) :: state
    real(dp) :: u_perp

    u_perp = wind_speed/sqrt(2.0_dp)
    call configure_fixture(mesh, cfg, 'field_line', .false.)
    cfg%sim%batch_count = 5_i32
    cfg%sim%dt = 2.0e-11_dp
    cfg%sim%max_step = 4000_i32
    cfg%sim%batch_duration = 1.0e-5_dp
    cfg%sim%solver%method = 'direct'
    cfg%periodic2%nonzero_mode_backend = 'panel_spectral_reference'
    cfg%periodic2%zero_mode_policy = 'exclude_k0'
    cfg%periodic2%lower_boundary_model = 'e_top_from_sheath'
    cfg%periodic2%reference_mode_layers = 2_i32
    cfg%periodic2%panel_quadrature_order = 4_i32
    cfg%surface_current%imf_cone_angle_deg = 45.0_dp
    cfg%surface_current%field_line_x_r = 0.0_dp
    cfg%surface_current%has_field_line_x_r = .true.
    cfg%surface_current%field_line_side = 1_i32
    cfg%surface_current%field_line_transition = 'poisson'
    cfg%particle_species(1:2)%drift_velocity(1) = u_perp
    cfg%particle_species(1:2)%drift_velocity(3) = u_perp
    cfg%particle_species(1:2)%has_target_macro_particles_per_batch = .true.
    cfg%particle_species(1:2)%target_macro_particles_per_batch = 32_i32
    cfg%particle_species(1:2)%w_particle = 1.0_dp
    cfg%particle_species(2)%temperature_k = 0.0_dp

    allocate (state%macro_residual(2), state%boundary_macro_residual(6, 2))
    state%macro_residual = 0.0_dp
    state%boundary_macro_residual = 0.0_dp
    call prepare_periodic2_collision_mesh(mesh, cfg%sim)
    call run_absorption_insulator(mesh, cfg, stats, inject_state=state)
    call assert_equal_i32(stats%batches, 5_i32, 'deep night mini simulation completed 5 batches')
    call assert_true(stats%absorbed > 0_i64, 'deep night mini simulation absorbed particles')
    call assert_close_dp(sum(mesh%q_elem), 0.0_dp, 1.0e-22_dp, 'zero net current keeps total surface charge near zero')
  end subroutine check_2100lt_night_mini_simulation

  pure real(dp) function table_flux_above(edges, flux, low_ev) result(total)
    real(dp), intent(in) :: edges(:), flux(:), low_ev
    real(dp) :: lo, hi, span
    integer :: i

    total = 0.0_dp
    do i = 1, size(flux)
      if (edges(i + 1) <= low_ev) cycle
      if (edges(i) >= low_ev) then
        total = total + flux(i)
      else
        lo = edges(i)
        hi = edges(i + 1)
        span = hi - lo
        if (span > 0.0_dp) total = total + flux(i)*((hi - low_ev)/span)
      end if
    end do
  end function table_flux_above

  real(dp) function plane_height(app, fixture_mesh) result(height)
    type(app_config), intent(in) :: app
    type(mesh_type), intent(in) :: fixture_mesh
    type(irradiation_cell_contract_type) :: cell
    integer(i32) :: status
    character(len=256) :: message

    call resolve_irradiation_cell_contract(app, cell, status, message)
    height = cell%wall_height_above_mesh(fixture_mesh)
  end function plane_height

  subroutine configure_fixture(fixture_mesh, fixture_cfg, closure, with_photo)
    type(mesh_type), intent(out) :: fixture_mesh
    type(app_config), intent(out) :: fixture_cfg
    character(len=*), intent(in) :: closure
    logical, intent(in) :: with_photo
    real(dp) :: v0(3, 2), v1(3, 2), v2(3, 2)
    integer :: s, nsp

    v0(:, 1) = [0.0_dp, 0.0_dp, 2.0e-6_dp]
    v1(:, 1) = [cell_width, 0.0_dp, 2.0e-6_dp]
    v2(:, 1) = [0.0_dp, cell_width, 2.0e-6_dp]
    v0(:, 2) = [cell_width, 0.0_dp, 2.0e-6_dp]
    v1(:, 2) = [cell_width, cell_width, 2.0e-6_dp]
    v2(:, 2) = [0.0_dp, cell_width, 2.0e-6_dp]
    call init_mesh(fixture_mesh, v0, v1, v2, q0=[0.0_dp, 0.0_dp])
    fixture_mesh%elem_vacuum_sign = 1_i32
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
    fixture_cfg%surface_current%outflow_refresh_batches = 0_i32
    fixture_cfg%surface_current%include_reflected_electrons = .false.
    nsp = merge(3, 2, with_photo)
    fixture_cfg%n_particle_species = int(nsp, i32)
    do s = 1, nsp
      fixture_cfg%particle_species(s) = species_from_defaults()
      fixture_cfg%particle_species(s)%surface_charge_closure = 'fixed_current'
      fixture_cfg%particle_species(s)%drift_velocity = 0.0_dp
    end do
    fixture_cfg%particle_species(1)%species_key = 'electron'
    fixture_cfg%particle_species(1)%q_particle = -qe
    fixture_cfg%particle_species(1)%m_particle = electron_mass
    fixture_cfg%particle_species(1)%temperature_k = wind_te_ev*kelvin_per_ev
    fixture_cfg%particle_species(2)%species_key = 'ion'
    fixture_cfg%particle_species(2)%q_particle = qe
    fixture_cfg%particle_species(2)%m_particle = proton_mass
    fixture_cfg%particle_species(2)%temperature_k = 10.0_dp*kelvin_per_ev
    do s = 1, 2
      fixture_cfg%particle_species(s)%source_mode = 'volume_seed'
      fixture_cfg%particle_species(s)%npcls_per_step = 0_i32
      fixture_cfg%particle_species(s)%boundary_inflow_high(3) = particle_inflow_reservoir
      fixture_cfg%particle_species(s)%number_density_m3 = wind_density
      fixture_cfg%particle_species(s)%drift_velocity(3) = -wind_speed
    end do
    if (with_photo) then
      fixture_cfg%surface_current%photoelectron_species = 'photoelectron'
      fixture_cfg%surface_current%solar_elevation_deg = 45.0_dp
      fixture_cfg%surface_current%photoelectron_source_scale = 1.0_dp
      fixture_cfg%surface_current%photoelectron_ref_density_m3 = &
        pe_zenith_current_a_m2/qe/sqrt(qe*pe_temperature_ev/(2.0_dp*pi*electron_mass))
      fixture_cfg%particle_species(3)%species_key = 'photoelectron'
      fixture_cfg%particle_species(3)%source_mode = 'photo_raycast'
      fixture_cfg%particle_species(3)%q_particle = -qe
      fixture_cfg%particle_species(3)%m_particle = electron_mass
      fixture_cfg%particle_species(3)%temperature_k = pe_temperature_ev*kelvin_per_ev
      fixture_cfg%particle_species(3)%inject_face = 'z_high'
      fixture_cfg%particle_species(3)%deposit_opposite_charge_on_emit = .true.
      fixture_cfg%particle_species(3)%emit_current_density_a_m2 = pe_zenith_current_a_m2
    else
      fixture_cfg%surface_current%photoelectron_species = ''
      fixture_cfg%surface_current%solar_elevation_deg = 0.0_dp
      fixture_cfg%surface_current%photoelectron_source_scale = 0.0_dp
      fixture_cfg%surface_current%photoelectron_ref_density_m3 = 0.0_dp
    end if
  end subroutine configure_fixture

end program test_field_line_closure
