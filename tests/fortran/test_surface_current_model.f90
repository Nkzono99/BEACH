!> 自動表面電流modelのdispatchとZhao電流分解を検証する。
program test_surface_current_model
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use bem_kinds, only: dp, i32
  use bem_constants, only: qe, kelvin_per_ev
  use bem_types, only: bc_open, bc_periodic
  use bem_app_config, only: app_config, default_app_config
  use bem_app_config_types, only: particle_species_spec
  use bem_surface_closure_contract, only: surface_closure_contract_type
  use bem_surface_current_model, only: &
    surface_current_model_result_type, evaluate_surface_current_model, evaluate_surface_closure, &
    solve_zhao_outflow_closure, refresh_zhao_outflow_closure, solve_fixed_outflow_closure
  use bem_irradiation_cell_contract, only: &
    irradiation_cell_contract_type, resolve_irradiation_cell_contract, irradiation_cell_ok
  use bem_outflow_spectrum, only: outflow_spectrum_bins, outflow_spectrum_edges_ev, outflow_spectrum_bin
  use sheath_model, only: log_energy_edges, sheath_matching_iteration, sheath_matching_conditions, &
                          fixed_reservoir_matching_iteration
  use test_support, only: test_init, test_begin, test_end, test_summary, assert_true, assert_close_dp, &
                          assert_equal_i32
  implicit none

  type(app_config) :: cfg
  type(surface_current_model_result_type) :: result
  type(surface_closure_contract_type) :: closure
  type(surface_current_model_result_type) :: refreshed
  character(len=256) :: message
  real(dp) :: barrier_v, expected_escape, cold_phi_m
  real(dp) :: edges(outflow_spectrum_bins + 1), spectrum(outflow_spectrum_bins), tail_spectrum(outflow_spectrum_bins)
  type(surface_current_model_result_type) :: maxwell_root
  integer(i32) :: j, status
  logical :: success
  type(irradiation_cell_contract_type) :: cell
  type(sheath_matching_iteration) :: outer
  type(sheath_matching_conditions) :: accepted_plane, current_plane

  call test_init(20)

  call test_begin('none_dispatch')
  call default_app_config(cfg)
  call evaluate_surface_current_model(cfg, result)
  call assert_true(.not. result%active, 'none current model must stay inactive')
  call evaluate_surface_closure(cfg, closure)
  call assert_true(.not. closure%active, 'none surface closure must stay inactive')
  call test_end()

  call test_begin('zhao_stationary_type_b_channels')
  call configure_zhao_fixture(cfg)
  cfg%surface_current%zhao_branch = 'b'
  call evaluate_surface_current_model(cfg, result)
  call assert_true(result%outer_branch == 'B', 'explicit Zhao Type B was not selected')
  call assert_current_decomposition(result, 'Type B')
  call assert_true(ieee_is_finite(result%top_field_v_m) .and. result%top_field_v_m > 0.0_dp, &
                   'Type B top field sign and finiteness')
  call assert_kinetic_contract(result, 0.0_dp, 'Type B')
  call test_end()

  call test_begin('zhao_stationary_type_c_channels')
  call configure_zhao_fixture(cfg, alpha_deg=10.0_dp)
  cfg%surface_current%zhao_branch = 'c'
  call evaluate_surface_current_model(cfg, result)
  call assert_true(result%outer_branch == 'C', 'explicit Zhao Type C was not selected')
  call assert_current_decomposition(result, 'Type C')
  call assert_true(ieee_is_finite(result%top_field_v_m) .and. result%top_field_v_m < 0.0_dp, &
                   'Type C top field sign and finiteness')
  call assert_kinetic_contract(result, 0.0_dp, 'Type C')
  call test_end()

  call test_begin('zhao_stationary_type_a_known_root_and_channels')
  call configure_zhao_fixture(cfg)
  call evaluate_surface_current_model(cfg, result)
  call assert_true(result%outer_branch == 'A', 'alpha=60 Zhao model must select Type A')
  ! sheath-model の J=0 根（太陽高度60度、無drift電子、冷たいイオン）。
  call assert_close_dp(result%phi0_v, 3.8401890937376293_dp, 5.0e-6_dp, 'Zhao phi0 mismatch')
  call assert_close_dp(result%phi_m_v, -0.33165814284053974_dp, 5.0e-6_dp, 'Zhao phi_m mismatch')
  call assert_close_dp( &
    result%ambient_electron_density_m3, 9.916982425098775e6_dp, 5.0e1_dp, &
    'Zhao ambient electron density mismatch' &
    )
  call assert_close_dp( &
    result%photoelectron_escape_current_density_a_m2, 3.308285627995705e-7_dp, 5.0e-13_dp, &
    'Zhao PE escape current mismatch' &
    )
  call assert_current_decomposition(result, 'Type A')
  call assert_true(ieee_is_finite(result%top_field_v_m) .and. result%top_field_v_m > 0.0_dp, &
                   'Type A top field sign and finiteness')
  call assert_close_dp(result%reference_area_m2, 2.0_dp, 0.0_dp, 'configured reference area mismatch')
  call assert_close_dp( &
    result%species(3)%escaped_particle_current_a, &
    -2.0_dp*result%photoelectron_escape_current_density_a_m2, 1.0e-18_dp, &
    'Zhao PE escape target did not use the configured reference area' &
    )
  call assert_kinetic_contract(result, result%phi_m_v, 'Type A')
  call test_end()

  call test_begin('zhao_warm_ions_use_species_temperature_and_pressure_factor')
  ! 太陽風では入口エネルギー (約 1 keV) が T_i よりはるかに大きく、流体圧力項は根をほとんど動かさない。
  ! それでも温度と係数は sheath-model へ渡り、収支は閉じたままでなければならない。
  call configure_zhao_fixture(cfg)
  call evaluate_surface_current_model(cfg, result)
  cold_phi_m = result%phi_m_v
  cfg%particle_species(2)%temperature_k = 10.0_dp*kelvin_per_ev
  cfg%surface_current%zhao_ion_pressure_factor = 3.0_dp
  call evaluate_surface_current_model(cfg, result)
  call assert_true(result%active .and. result%outer_branch == 'A', 'warm-ion Zhao root must stay Type A')
  call assert_true(result%phi_m_v /= cold_phi_m, 'warm ions must enter the outer root')
  call assert_close_dp(result%phi_m_v, cold_phi_m, 1.0e-3_dp, 'warm ions at 1 keV entry must shift phi_m by < 1 mV')
  call assert_current_decomposition(result, 'warm-ion Type A')
  call assert_kinetic_contract(result, result%phi_m_v, 'warm-ion Type A')
  call test_end()

  call test_begin('zhao_stationary_without_photoelectrons')
  call configure_zhao_fixture(cfg)
  cfg%n_particle_species = 2_i32
  cfg%surface_current%photoelectron_species = ''
  cfg%surface_current%solar_elevation_deg = 0.0_dp
  cfg%surface_current%photoelectron_ref_density_m3 = 0.0_dp
  cfg%surface_current%photoelectron_source_scale = 0.0_dp
  call evaluate_surface_current_model(cfg, result)
  call assert_true(result%active, 'no-PE Zhao current model must be active')
  call assert_true(.not. result%photoelectron_active, 'no-PE Zhao result must disable photoelectron channels')
  call assert_true(result%photoelectron_species_idx == 0_i32, 'no-PE Zhao result must not resolve a PE species')
  call assert_true(result%outer_branch == 'C', 'no-PE Zhao model must select Type C')
  call assert_true(all(result%species%has_absorbed_target), 'no-PE Zhao must target electron and ion absorption')
  call assert_true( &
    result%species(1)%absorbed_current_a < 0.0_dp .and. result%species(2)%absorbed_current_a > 0.0_dp, &
    'no-PE Zhao ambient target signs mismatch' &
    )
  call assert_true(.not. any(result%species%has_emission_target), 'no-PE Zhao must not create emission targets')
  call assert_true(.not. any(result%species%has_escape_target), 'no-PE Zhao must not create PE escape targets')
  call assert_close_dp(result%photoelectron_emission_current_density_a_m2, 0.0_dp, 0.0_dp, 'no-PE emission')
  call assert_close_dp(result%photoelectron_escape_current_density_a_m2, 0.0_dp, 0.0_dp, 'no-PE escape')
  call assert_close_dp(result%photoelectron_return_current_density_a_m2, 0.0_dp, 0.0_dp, 'no-PE return')
  call assert_close_dp(result%net_current_density_a_m2, 0.0_dp, 1.0e-12_dp, 'no-PE stationary net current')
  call assert_kinetic_contract(result, 0.0_dp, 'no-PE Zhao')
  call test_end()

  call test_begin('zhao_drifting_electrons_reject_type_a')
  ! 内向きdriftの電子で反射集団を持つA/Cは無限遠へ接続できない。autoは成立するBへ進む。
  call configure_zhao_fixture(cfg)
  cfg%particle_species(1)%drift_velocity = cfg%particle_species(2)%drift_velocity
  call evaluate_surface_current_model(cfg, result)
  call assert_true(result%outer_branch == 'B', 'drifting electrons must fall back to the admissible Type B')
  call assert_close_dp(result%phi0_v, 4.058764424794152_dp, 5.0e-6_dp, 'drifting-electron Type B phi0 mismatch')
  call assert_current_decomposition(result, 'drifting-electron Type B')
  cfg%surface_current%zhao_branch = 'a'
  call solve_zhao_outflow_closure( &
    cfg, result%outer_photoelectron_flux_m2_s, 2.2_dp, ' ', refreshed, success, message &
    )
  call assert_true(.not. success, 'drifting electrons with reflected slow electrons have no Type A profile')
  call assert_true(len_trim(message) > 0, 'rejected Type A must report a reason')
  ! Accepting a narrow negative-E^2 band next to upstream recovers the algebraic A root
  ! (reference solved independently in Python: phi0, phi_m, and a 42 mV band).
  cfg%surface_current%zhao_upstream_band_tolerance = 0.05_dp
  call solve_zhao_outflow_closure( &
    cfg, result%outer_photoelectron_flux_m2_s, 2.2_dp, ' ', refreshed, success, message &
    )
  call assert_true(success, 'tolerated drifting Type A failed: '//trim(message))
  call assert_true(refreshed%outer_branch == 'A', 'tolerated drifting root must stay Type A')
  call assert_close_dp(refreshed%phi0_v, 2.654426813939951_dp, 1.0e-6_dp, 'drifting Type A phi0 mismatch')
  call assert_close_dp(refreshed%phi_m_v, -1.189723811591865_dp, 1.0e-6_dp, 'drifting Type A phi_m mismatch')
  call assert_close_dp(refreshed%upstream_negative_band_v, 0.04203_dp, 2.0e-3_dp, 'drifting Type A band mismatch')
  call assert_current_decomposition(refreshed, 'tolerated drifting Type A')
  ! 場の下限でも同じ根を受理する。帯の内側の場の不足は mV/m の桁で、太陽風の運動電場 |u x B| と同程度。
  cfg%surface_current%zhao_upstream_band_tolerance = 0.0_dp
  cfg%surface_current%zhao_upstream_field_floor_v_m = 0.1_dp
  call solve_zhao_outflow_closure( &
    cfg, result%outer_photoelectron_flux_m2_s, 2.2_dp, ' ', refreshed, success, message &
    )
  call assert_true(success, 'field-floor drifting Type A failed: '//trim(message))
  call assert_close_dp(refreshed%phi0_v, 2.654426813939951_dp, 1.0e-6_dp, &
                       'field-floor Type A phi0 must match the width-tolerated root')
  call assert_true(refreshed%upstream_field_deficit_v_m > 1.0e-4_dp .and. refreshed%upstream_field_deficit_v_m < 0.1_dp, &
                   'field deficit inside the upstream band must be of order mV/m')
  ! The search itself is the sheath-model contract (test/test_upstream_band.f90). These two rejections only check
  ! that BEACH passes the configured floor and tolerance through instead of clamping or fixing them.
  cfg%surface_current%zhao_upstream_field_floor_v_m = 1.0e-5_dp
  call solve_zhao_outflow_closure( &
    cfg, result%outer_photoelectron_flux_m2_s, 2.2_dp, ' ', refreshed, success, message &
    )
  call assert_true(.not. success, 'a field deficit above the configured floor must be rejected')
  cfg%surface_current%zhao_upstream_field_floor_v_m = 0.0_dp
  cfg%surface_current%zhao_upstream_band_tolerance = 0.02_dp
  call solve_zhao_outflow_closure( &
    cfg, result%outer_photoelectron_flux_m2_s, 2.2_dp, ' ', refreshed, success, message &
    )
  call assert_true(.not. success, 'a band wider than the configured tolerance must be rejected')
  call test_end()

  call test_begin('zhao_outflow_refresh_with_emission_source_reproduces_root')
  call configure_zhao_fixture(cfg)
  cfg%sim%bc_low = [bc_periodic, bc_periodic, bc_open]
  cfg%sim%bc_high = [bc_periodic, bc_periodic, bc_open]
  call evaluate_surface_current_model(cfg, result)
  call solve_zhao_outflow_closure( &
    cfg, result%outer_photoelectron_flux_m2_s, result%outer_photoelectron_mean_energy_ev, ' ', refreshed, &
    success, message &
    )
  call assert_true(success, 'emission-source outer solve failed: '//trim(message))
  call assert_true(refreshed%outer_branch == result%outer_branch, 'emission-source outer branch mismatch')
  call assert_close_dp(refreshed%phi0_v, result%phi0_v, 1.0e-8_dp, 'emission-source phi0 mismatch')
  call assert_close_dp(refreshed%phi_m_v, result%phi_m_v, 1.0e-8_dp, 'emission-source phi_m mismatch')
  call assert_close_dp( &
    refreshed%photoelectron_escape_current_density_a_m2, result%photoelectron_escape_current_density_a_m2, &
    1.0e-9_dp*result%photoelectron_escape_current_density_a_m2, 'emission-source PE escape mismatch' &
    )
  call assert_close_dp( &
    refreshed%photoelectron_emission_current_density_a_m2, result%photoelectron_emission_current_density_a_m2, &
    0.0_dp, 'outer solve changed the surface emission' &
    )
  call assert_current_decomposition(refreshed, 'emission-source outer solve')
  call assert_true(result%has_plane_gauge .and. refreshed%has_plane_gauge, 'Zhao closure must publish its H gauge')
  call assert_close_dp(result%plane_gauge_potential_v, result%phi0_v, 0.0_dp, 'H gauge must be the wall potential')
  call assert_true(result%outer_return_cell_uniform, 'x/y periodic Zhao closure must return particles cell-uniformly')
  call test_end()

  call test_begin('zhao_outflow_refresh_uses_observed_outflow_as_outer_source')
  call configure_zhao_fixture(cfg)
  call evaluate_surface_current_model(cfg, result)
  call assert_true(.not. result%outer_return_cell_uniform, 'open x/y Zhao closure must keep crossing-point returns')
  call solve_zhao_outflow_closure( &
    cfg, 0.3_dp*result%outer_photoelectron_flux_m2_s, 4.0_dp, result%outer_branch, refreshed, success, message &
    )
  call assert_true(success, 'observed-outflow outer solve failed: '//trim(message))
  select case (refreshed%outer_branch)
  case ('A')
    barrier_v = refreshed%phi0_v - refreshed%phi_m_v
  case ('B')
    barrier_v = refreshed%phi0_v
  case default
    barrier_v = 0.0_dp
  end select
  ! Half-Maxwellian flux above the outer barrier, independent of the Zhao root equations.
  expected_escape = qe*0.3_dp*result%outer_photoelectron_flux_m2_s*exp(-barrier_v/4.0_dp)
  call assert_close_dp( &
    refreshed%photoelectron_escape_current_density_a_m2, expected_escape, 1.0e-9_dp*expected_escape, &
    'outer PE escape must be the observed source above the barrier' &
    )
  call assert_close_dp( &
    refreshed%photoelectron_emission_current_density_a_m2, result%photoelectron_emission_current_density_a_m2, &
    0.0_dp, 'observed outflow must not replace the surface emission' &
    )
  call assert_close_dp( &
    refreshed%outer_photoelectron_flux_m2_s, 0.3_dp*result%outer_photoelectron_flux_m2_s, 0.0_dp, &
    'outer source flux receipt mismatch' &
    )
  call assert_close_dp( &
    refreshed%net_current_density_a_m2, 0.0_dp, 1.0e-6_dp*refreshed%ion_current_density_a_m2, &
    'refreshed outer root must float' &
    )
  call assert_current_decomposition(refreshed, 'observed-outflow outer solve')
  call assert_close_dp(refreshed%plane_gauge_potential_v, refreshed%phi0_v, 0.0_dp, 'refreshed H gauge mismatch')
  call test_end()

  call test_begin('zhao_outflow_refresh_keeps_outer_root_when_closure_rejects')
  ! Type C の外部根では放出電子が全て脱出する。観測流出が表面放出を超えると根は解けても PE の帰還が
  ! 正になり closure が棄却する。呼出し側は前回の closure を使い続けるので、外部根も前回のまま残す。
  call configure_zhao_fixture(cfg, alpha_deg=10.0_dp)
  cfg%surface_current%zhao_branch = 'c'
  call resolve_irradiation_cell_contract(cfg, cell, status, message)
  call assert_true(status == irradiation_cell_ok, 'Type C fixture cell: '//trim(message))
  call evaluate_surface_current_model(cfg, result, cell, outer)
  accepted_plane = outer%conditions()
  call bin_shifted_half_maxwellian(1.05_dp*result%outer_photoelectron_flux_m2_s, 2.2_dp, 0.0_dp, spectrum)
  call refresh_zhao_outflow_closure( &
    cfg, outer, 1.05_dp*result%outer_photoelectron_flux_m2_s, 2.2_dp, spectrum, cell, refreshed, success, message &
    )
  call assert_true(.not. success, 'Type C escape above the surface emission must be rejected')
  current_plane = outer%conditions()
  call assert_close_dp(current_plane%emitted_outward_flux_m2_s, accepted_plane%emitted_outward_flux_m2_s, 0.0_dp, &
                       'rejected refresh must keep the accepted outer source')
  call assert_close_dp(current_plane%plane_potential_v, accepted_plane%plane_potential_v, 0.0_dp, &
                       'rejected refresh must keep the accepted outer root')
  ! The kept root still refreshes from an admissible observed outflow.
  call bin_shifted_half_maxwellian(0.95_dp*result%outer_photoelectron_flux_m2_s, 2.2_dp, 0.0_dp, spectrum)
  call refresh_zhao_outflow_closure( &
    cfg, outer, 0.95_dp*result%outer_photoelectron_flux_m2_s, 2.2_dp, spectrum, cell, refreshed, success, message &
    )
  call assert_true(success, 'admissible Type C refresh failed: '//trim(message))
  current_plane = outer%conditions()
  call assert_true(current_plane%emitted_outward_flux_m2_s < 0.99_dp*accepted_plane%emitted_outward_flux_m2_s, &
                   'accepted refresh must advance the outer source')
  call test_end()

  call test_begin('outflow_spectrum_bins_cover_energy_axis')
  edges = outflow_spectrum_edges_ev()
  call assert_close_dp(edges(1), 0.0_dp, 0.0_dp, 'first spectrum edge must be 0 eV')
  call assert_close_dp(edges(2), 1.0e-3_dp, 1.0e-15_dp, 'second spectrum edge must be 1 meV')
  call assert_close_dp(edges(outflow_spectrum_bins + 1), 1.0e3_dp, 1.0e-9_dp, 'last spectrum edge must be 1 keV')
  call assert_true(all(edges(2:) > edges(:outflow_spectrum_bins)), 'spectrum edges must increase')
  ! The observed spectrum becomes a sheath-model source on the library's own outflow grid.
  call assert_true(all(edges == log_energy_edges()), 'spectrum edges must equal the sheath-model outflow grid')
  do j = 2_i32, outflow_spectrum_bins
    call assert_equal_i32( &
      outflow_spectrum_bin(sqrt(edges(j)*edges(j + 1))), j, 'bin centre must fall in its own bin' &
      )
  end do
  call assert_equal_i32(outflow_spectrum_bin(0.0_dp), 1_i32, 'zero energy must fall in the first bin')
  call assert_equal_i32(outflow_spectrum_bin(5.0e-4_dp), 1_i32, 'sub-meV energy must fall in the first bin')
  call assert_equal_i32(outflow_spectrum_bin(-1.0_dp), 1_i32, 'negative energy must fall in the first bin')
  call assert_equal_i32( &
    outflow_spectrum_bin(1.0e5_dp), outflow_spectrum_bins, 'energy above 1 keV must fall in the last bin' &
    )
  call test_end()

  call test_begin('zhao_outflow_refresh_binned_maxwellian_matches_analytic_source')
  ! 半Maxwell源をbinへ積分した外部源は、解析的な半Maxwell源と同じ根を与える（bin内一定の離散化誤差だけ）。
  call configure_zhao_fixture(cfg)
  call evaluate_surface_current_model(cfg, result)
  call solve_zhao_outflow_closure( &
    cfg, 0.3_dp*result%outer_photoelectron_flux_m2_s, 4.0_dp, result%outer_branch, maxwell_root, success, message &
    )
  call assert_true(success, 'analytic outer solve failed: '//trim(message))
  call bin_shifted_half_maxwellian(0.3_dp*result%outer_photoelectron_flux_m2_s, 4.0_dp, 0.0_dp, spectrum)
  call solve_zhao_outflow_closure( &
    cfg, 0.3_dp*result%outer_photoelectron_flux_m2_s, 4.0_dp, result%outer_branch, refreshed, success, message, &
    outer_spectrum_m2_s=spectrum &
    )
  call assert_true(success, 'binned outer solve failed: '//trim(message))
  call assert_true(refreshed%outer_branch == maxwell_root%outer_branch, 'binned outer branch mismatch')
  call assert_close_dp(refreshed%phi0_v, maxwell_root%phi0_v, 0.02_dp, 'binned phi0 mismatch')
  call assert_close_dp(refreshed%phi_m_v, maxwell_root%phi_m_v, 0.02_dp, 'binned phi_m mismatch')
  call assert_close_dp( &
    refreshed%photoelectron_escape_current_density_a_m2, maxwell_root%photoelectron_escape_current_density_a_m2, &
    0.01_dp*maxwell_root%photoelectron_escape_current_density_a_m2, 'binned PE escape mismatch' &
    )
  call assert_true( &
    all(refreshed%outer_photoelectron_spectrum_m2_s == spectrum), 'outer spectrum receipt must keep the input' &
    )
  call assert_true( &
    all(maxwell_root%outer_photoelectron_spectrum_m2_s == 0.0_dp), 'analytic source must not publish a spectrum' &
    )
  call assert_current_decomposition(refreshed, 'binned outer solve')
  call test_end()

  call test_begin('zhao_outflow_refresh_keeps_outflow_tail_shape')
  ! 三層レゴリスの流出に似た、2.2 eV の本体（85%）と加速された 40 eV の裾（15%）。平均 7.87 eV は裾で決まり、
  ! 同じ平均の半Maxwellへ縮約すると障壁を越える電子を過大に数えて A の根を失う。スペクトルのままなら A の根がある。
  call configure_zhao_fixture(cfg)
  cfg%particle_species(1)%temperature_k = 10.0_dp*kelvin_per_ev
  cfg%particle_species(1)%drift_velocity = [0.0_dp, 0.0_dp, -4.0e5_dp]
  cfg%particle_species(2)%number_density_m3 = 5.0e6_dp
  cfg%particle_species(2)%drift_velocity = [0.0_dp, 0.0_dp, -4.0e5_dp]
  cfg%surface_current%zhao_branch = 'a'
  cfg%surface_current%zhao_upstream_band_tolerance = 0.3_dp
  call bin_shifted_half_maxwellian(0.85_dp*2.84e12_dp, 2.2_dp, 0.0_dp, spectrum)
  call bin_shifted_half_maxwellian(0.15_dp*2.84e12_dp, 40.0_dp, 0.0_dp, tail_spectrum)
  spectrum = spectrum + tail_spectrum
  call solve_zhao_outflow_closure( &
    cfg, 2.84e12_dp, 7.87_dp, 'A', refreshed, success, message, outer_spectrum_m2_s=spectrum &
    )
  call assert_true(success, 'body-and-tail spectrum lost its Type A root: '//trim(message))
  call assert_true(refreshed%outer_branch == 'A', 'body-and-tail root must stay Type A')
  ! sheath-model を直接使った同じ源の根（φ0 = 1.376 V、上流の帯 41 mV）。
  call assert_close_dp(refreshed%phi0_v, 1.376_dp, 5.0e-3_dp, 'body-and-tail phi0 mismatch')
  barrier_v = refreshed%phi0_v - refreshed%phi_m_v
  ! bin内で一定の dGamma/dK のまま障壁より上を数える。Zhaoの根の式とは独立に、源の分割だけを検証する。
  expected_escape = 0.0_dp
  edges = outflow_spectrum_edges_ev()
  do j = 1_i32, outflow_spectrum_bins
    if (edges(j) >= barrier_v) then
      expected_escape = expected_escape + spectrum(j)
    else if (edges(j + 1) > barrier_v) then
      expected_escape = expected_escape + spectrum(j)*(edges(j + 1) - barrier_v)/(edges(j + 1) - edges(j))
    end if
  end do
  expected_escape = qe*expected_escape
  call assert_close_dp( &
    refreshed%photoelectron_escape_current_density_a_m2, expected_escape, 1.0e-6_dp*expected_escape, &
    'outer PE escape must be the binned source above the barrier' &
    )
  ! The fixture must discriminate the spectrum from its mean-energy half-Maxwellian proxy at the same barrier.
  call assert_true( &
    abs(expected_escape - qe*2.84e12_dp*exp(-barrier_v/7.87_dp)) > 0.1_dp*expected_escape, &
    'body-and-tail escape must differ from the mean-energy half-Maxwellian proxy' &
    )
  call assert_current_decomposition(refreshed, 'body-and-tail outer solve')
  call test_end()

  call test_begin('zhao_outflow_refresh_rejects_empty_source')
  call configure_zhao_fixture(cfg)
  call solve_zhao_outflow_closure(cfg, 0.0_dp, 2.0_dp, 'A', refreshed, success, message)
  call assert_true(.not. success, 'empty observed outflow must not produce an outer root')
  call assert_true(len_trim(message) > 0, 'empty observed outflow must report a reason')
  spectrum = 0.0_dp
  call solve_zhao_outflow_closure( &
    cfg, 1.0e12_dp, 2.0_dp, 'A', refreshed, success, message, outer_spectrum_m2_s=spectrum &
    )
  call assert_true(.not. success, 'an empty outer spectrum must not produce an outer root')
  spectrum(10) = -1.0_dp
  spectrum(20) = 2.0e12_dp
  call solve_zhao_outflow_closure( &
    cfg, 1.0e12_dp, 2.0_dp, 'A', refreshed, success, message, outer_spectrum_m2_s=spectrum &
    )
  call assert_true(.not. success, 'a negative outer spectrum bin must be rejected')
  call test_end()

  call test_begin('secondary_electron_barrier_role_and_pe_escape_partner')
  call configure_zhao_fixture(cfg)
  cfg%n_particle_species = 4_i32
  cfg%particle_species(4) = particle_species_spec()
  cfg%particle_species(4)%enabled = .true.
  cfg%particle_species(4)%species_key = 'secondary'
  cfg%particle_species(4)%source_mode = 'secondary_emission'
  cfg%surface_current%secondary_electron_species = 'secondary'
  cfg%sim%bc_low(1:2) = bc_periodic
  cfg%sim%bc_high(1:2) = bc_periodic
  call evaluate_surface_current_model(cfg, result)
  call assert_true(result%species(4)%has_outflow_kinetic_barrier, 'SEE must have the PE kinetic barrier role')
  call assert_close_dp(result%species(4)%outflow_barrier_potential_v, result%species(3)%outflow_barrier_potential_v, &
                       0.0_dp, 'SEE and PE barrier potentials must agree')
  call assert_equal_i32(result%kinetic_face, 6_i32, 'SEE barrier face')
  call assert_true(result%outer_return_cell_uniform, 'SEE uses the periodic-cell outer return map')
  call assert_true(.not. result%species(4)%has_absorbed_target .and. .not. result%species(4)%has_emission_target .and. &
                   .not. result%species(4)%has_escape_target, 'SEE must stay fully tracked')
  ! PE の目標は PE+SEE 合算の根の脱出束を持ち、追跡した SEE 脱出は各バッチの固定電流 closure が差し引く。
  call assert_equal_i32(result%species(3)%escape_partner_species, 4_i32, 'PE escape target must subtract the tracked SEE escape')
  call assert_equal_i32(result%species(4)%escape_partner_species, 0_i32, 'SEE has no escape partner')
  call solve_zhao_outflow_closure(cfg, result%outer_photoelectron_flux_m2_s, 2.2_dp, 'A', refreshed, success, message)
  call assert_true(success, 'mixed emission source solve: '//trim(message))
  call assert_close_dp(refreshed%species(3)%escaped_particle_current_a, &
                       -refreshed%photoelectron_escape_current_density_a_m2*refreshed%reference_area_m2, &
                       1.0e-20_dp, 'PE escape target must carry the combined root escape')
  call assert_close_dp(refreshed%species(3)%absorbed_current_a, &
                       -refreshed%species(3)%escaped_particle_current_a - refreshed%species(3)%emission_current_a, &
                       1.0e-20_dp, 'PE return target must remain escape minus emission')
  call assert_equal_i32(refreshed%species(3)%escape_partner_species, 4_i32, 'refreshed root must keep the SEE escape partner')
  call test_end()

  call test_begin('mixed_type_c_pins_secondary_and_lets_pe_escape')
  ! Type C では放出電子の帰還が 0 で、PE の帰還は SEE 脱出の揺らぎを吸収できない（#48）。PE は帰還 0・脱出 = 放出、
  ! SEE は根の脱出 − PE 放出を取り分として帰還・脱出・放出を根に固定する。
  call configure_zhao_fixture(cfg, alpha_deg=10.0_dp)
  cfg%surface_current%zhao_branch = 'c'
  cfg%n_particle_species = 4_i32
  cfg%particle_species(4) = particle_species_spec()
  cfg%particle_species(4)%enabled = .true.
  cfg%particle_species(4)%species_key = 'secondary'
  cfg%particle_species(4)%source_mode = 'secondary_emission'
  cfg%surface_current%secondary_electron_species = 'secondary'
  cfg%sim%bc_low(1:2) = bc_periodic
  cfg%sim%bc_high(1:2) = bc_periodic
  call evaluate_surface_current_model(cfg, result)
  call assert_true(result%outer_branch == 'C', 'mixed initial root must be Type C')
  call assert_equal_i32(result%species(3)%escape_partner_species, 0_i32, 'Type C PE has no SEE escape partner')
  call assert_close_dp(result%species(3)%absorbed_current_a, 0.0_dp, 0.0_dp, 'Type C PE has no return target')
  call assert_close_dp(result%species(3)%escaped_particle_current_a, -result%species(3)%emission_current_a, 0.0_dp, &
                       'Type C PE escape target equals its emission')
  call assert_true(result%species(4)%has_absorbed_target .and. result%species(4)%has_emission_target .and. &
                   result%species(4)%has_escape_target .and. result%species(4)%emission_target_from_tracked_source, &
                   'Type C pins the SEE channels to the root')
  call assert_close_dp(result%species(4)%escaped_particle_current_a, 0.0_dp, 1.0e-12_dp*result%species(3)%emission_current_a, &
                       'PE-only source leaves no SEE share of the root escape')
  ! 弱い PE の Type C 根は、外部源をわずかに増やした範囲でだけ Type C に留まる。
  call solve_zhao_outflow_closure(cfg, 1.05_dp*result%outer_photoelectron_flux_m2_s, 1.0_dp, 'C', refreshed, &
                                  success, message)
  call assert_true(success .and. refreshed%outer_branch == 'C', 'mixed Type C outflow solve: '//trim(message))
  call assert_true(refreshed%species(4)%escaped_particle_current_a < 0.0_dp, 'refreshed SEE share of the root escape is positive')
  call assert_close_dp(refreshed%species(3)%escaped_particle_current_a + refreshed%species(4)%escaped_particle_current_a, &
                       -refreshed%photoelectron_escape_current_density_a_m2*refreshed%reference_area_m2, &
                       1.0e-12_dp*refreshed%species(3)%emission_current_a, 'PE and SEE escape targets share the root escape')
  call assert_close_dp(refreshed%species(4)%emission_current_a + refreshed%species(4)%absorbed_current_a + &
                       refreshed%species(4)%escaped_particle_current_a, 0.0_dp, &
                       1.0e-12_dp*refreshed%species(4)%emission_current_a, 'SEE emission minus return must equal its escape share')
  call assert_close_dp(refreshed%species(3)%absorbed_current_a, 0.0_dp, 0.0_dp, 'refreshed Type C PE has no return target')
  cfg%surface_current%outflow_refresh_batches = 1_i32
  cfg%surface_current%include_reflected_electrons = .true.
  call evaluate_surface_current_model(cfg, result)
  call assert_equal_i32(result%species(4)%reflected_electron_species, 1_i32, 'Type C SEE subtracts the reflected electrons')
  call assert_equal_i32(result%species(3)%reflected_electron_species, 0_i32, 'Type C PE keeps its pinned targets')
  call test_end()

  call test_begin('secondary_only_closure_targets_secondary_reabsorption')
  ! PE がなければ根の脱出束・帰還束は全て SEE のもの。帰還・脱出を根の値に、放出の反作用電荷を根の外側源に固定する。
  call configure_zhao_fixture(cfg)
  cfg%n_particle_species = 3_i32
  cfg%particle_species(3) = particle_species_spec()
  cfg%particle_species(3)%enabled = .true.
  cfg%particle_species(3)%species_key = 'secondary'
  cfg%particle_species(3)%source_mode = 'secondary_emission'
  cfg%surface_current%secondary_electron_species = 'secondary'
  cfg%surface_current%photoelectron_species = ''
  cfg%surface_current%solar_elevation_deg = 0.0_dp
  cfg%surface_current%photoelectron_ref_density_m3 = 0.0_dp
  cfg%surface_current%photoelectron_source_scale = 0.0_dp
  cfg%sim%bc_low(1:2) = bc_periodic
  cfg%sim%bc_high(1:2) = bc_periodic
  call evaluate_surface_current_model(cfg, result)
  call assert_true(result%outer_branch == 'C' .and. .not. result%photoelectron_active, &
                   'SEE-only initial root is the zero-source Type C')
  call assert_true(result%species(3)%has_absorbed_target .and. result%species(3)%has_emission_target .and. &
                   result%species(3)%has_escape_target .and. result%species(3)%emission_target_from_tracked_source, &
                   'SEE-only closure must pin SEE return, emission and escape to the root')
  call assert_equal_i32(result%species(3)%escape_partner_species, 0_i32, 'SEE-only has no escape partner')
  call assert_close_dp(result%species(3)%escaped_particle_current_a, 0.0_dp, 0.0_dp, 'zero-source root has no SEE escape')
  call assert_close_dp(result%species(3)%emission_current_a, 0.0_dp, 0.0_dp, 'zero-source root has no SEE emission target')
  call assert_close_dp(result%species(3)%absorbed_current_a, 0.0_dp, 0.0_dp, 'zero-source root has no SEE return target')
  ! 観測した SEE 流出で根を解き直すと、SEE の脱出目標は根の脱出束になる。
  call bin_shifted_half_maxwellian(1.0e12_dp, 2.0_dp, 0.0_dp, spectrum)
  call solve_zhao_outflow_closure(cfg, 1.0e12_dp, 2.0_dp, 'C', refreshed, success, message, outer_spectrum_m2_s=spectrum)
  call assert_true(success, 'SEE-only outflow solve: '//trim(message))
  call assert_true(refreshed%photoelectron_escape_current_density_a_m2 > 0.0_dp, 'SEE outflow must give a root escape')
  call assert_close_dp(refreshed%species(3)%escaped_particle_current_a, &
                       -refreshed%photoelectron_escape_current_density_a_m2*refreshed%reference_area_m2, &
                       1.0e-20_dp, 'SEE escape target must carry the root escape')
  call assert_true(refreshed%species(3)%emission_target_from_tracked_source .and. refreshed%species(3)%has_absorbed_target .and. &
                   refreshed%species(3)%has_emission_target, 'refreshed SEE-only root keeps the tracked-source emission target')
  call assert_true(refreshed%species(3)%absorbed_current_a <= 0.0_dp .and. refreshed%species(3)%emission_current_a > 0.0_dp, &
                   'SEE return target charges negative and the emission target positive')
  call assert_close_dp(refreshed%species(3)%emission_current_a + refreshed%species(3)%absorbed_current_a + &
                       refreshed%species(3)%escaped_particle_current_a, 0.0_dp, &
                       1.0e-12_dp*refreshed%species(3)%emission_current_a, 'SEE emission minus return must equal the root escape')
  call test_end()

  call test_begin('reflected_electrons_route_through_the_emitting_species')
  ! 反射電子を外部源に含めると、電子の吸収目標は追跡した脱出を足し戻し、PE（なければ SEE）の目標から差し引く。
  call configure_zhao_fixture(cfg)
  cfg%surface_current%outflow_refresh_batches = 1_i32
  cfg%surface_current%include_reflected_electrons = .true.
  call evaluate_surface_current_model(cfg, result)
  call assert_equal_i32(result%species(3)%reflected_electron_species, 1_i32, 'PE subtracts the tracked reflected electrons')
  call assert_true(result%species(1)%absorbed_target_credits_tracked_escape, 'electron absorbed target credits its tracked escape')
  call assert_true(.not. any(result%species(2:3)%absorbed_target_credits_tracked_escape) .and. &
                   all(result%species(1:2)%reflected_electron_species == 0_i32), &
                   'only the electron and PE carry the reflected flags')
  cfg%surface_current%include_reflected_electrons = .false.
  call evaluate_surface_current_model(cfg, result)
  call assert_true(all(result%species%reflected_electron_species == 0_i32) .and. &
                   .not. any(result%species%absorbed_target_credits_tracked_escape), 'switch off leaves the closure unchanged')
  cfg%particle_species(3)%source_mode = 'secondary_emission'
  cfg%particle_species(3)%species_key = 'secondary'
  cfg%surface_current%secondary_electron_species = 'secondary'
  cfg%surface_current%photoelectron_species = ''
  cfg%surface_current%solar_elevation_deg = 0.0_dp
  cfg%surface_current%photoelectron_ref_density_m3 = 0.0_dp
  cfg%surface_current%photoelectron_source_scale = 0.0_dp
  cfg%sim%bc_low(1:2) = bc_periodic
  cfg%sim%bc_high(1:2) = bc_periodic
  cfg%surface_current%include_reflected_electrons = .true.
  call evaluate_surface_current_model(cfg, result)
  call assert_equal_i32(result%species(3)%reflected_electron_species, 1_i32, 'without PE the SEE subtracts the reflected electrons')
  call assert_true(result%species(1)%absorbed_target_credits_tracked_escape, 'SEE-only electron target also credits its escape')
  call test_end()

  call test_begin('reflected_only_closure_pins_the_electron_to_the_root')
  ! PE も SEE もなく反射電子だけを外部源に数えるとき、電子の吸収は根の流入 − 脱出、脱出は根の脱出に固定される。
  call configure_zhao_fixture(cfg)
  cfg%n_particle_species = 2_i32
  cfg%surface_current%photoelectron_species = ''
  cfg%surface_current%solar_elevation_deg = 0.0_dp
  cfg%surface_current%photoelectron_ref_density_m3 = 0.0_dp
  cfg%surface_current%photoelectron_source_scale = 0.0_dp
  cfg%sim%bc_low(1:2) = bc_periodic
  cfg%sim%bc_high(1:2) = bc_periodic
  cfg%surface_current%outflow_refresh_batches = 1_i32
  cfg%surface_current%include_reflected_electrons = .true.
  call evaluate_surface_current_model(cfg, result)
  call assert_true(result%outer_branch == 'C', 'reflected-only initial root is the zero-source Type C')
  call assert_true(result%species(1)%has_escape_target .and. .not. result%species(1)%absorbed_target_credits_tracked_escape .and. &
                   all(result%species%reflected_electron_species == 0_i32), 'electron channels are pinned, not credited')
  call assert_close_dp(result%species(1)%escaped_particle_current_a, 0.0_dp, 0.0_dp, 'zero-source root has no escape')
  call assert_close_dp(result%species(1)%absorbed_current_a + result%species(2)%absorbed_current_a, 0.0_dp, &
                       1.0e-9_dp*abs(result%species(2)%absorbed_current_a), 'zero-source electron and ion targets close')
  call bin_shifted_half_maxwellian(5.0e10_dp, 3.0_dp, 0.0_dp, spectrum)
  call solve_zhao_outflow_closure(cfg, 5.0e10_dp, 3.0_dp, 'C', refreshed, success, message, outer_spectrum_m2_s=spectrum)
  call assert_true(success, 'reflected-only outflow solve: '//trim(message))
  call assert_true(refreshed%photoelectron_escape_current_density_a_m2 > 0.0_dp, 'reflected outflow gives a root escape')
  call assert_close_dp(refreshed%species(1)%escaped_particle_current_a, &
                       -refreshed%photoelectron_escape_current_density_a_m2*refreshed%reference_area_m2, &
                       1.0e-20_dp, 'electron escape target carries the root escape')
  call assert_close_dp(refreshed%species(1)%absorbed_current_a, &
                       (refreshed%electron_current_density_a_m2 + refreshed%photoelectron_escape_current_density_a_m2)* &
                       refreshed%reference_area_m2, 1.0e-20_dp, 'electron absorbed target is root inflow minus escape')
  call assert_close_dp(refreshed%species(1)%absorbed_current_a + refreshed%species(2)%absorbed_current_a, 0.0_dp, &
                       1.0e-9_dp*abs(refreshed%species(2)%absorbed_current_a), 'refreshed electron and ion targets close')
  call test_end()

  call test_begin('fixed_reservoir_midnight_kappa_bare_and_see_roots')
  call check_fixed_midnight_kappa_see()
  call test_end()

  call test_summary()

contains

  !> 法線エネルギーで K_c だけずらした半Maxwell流束 dGamma/dK ~ exp(-(K-K_c)/T) を出力binへ厳密に積分する。
  subroutine bin_shifted_half_maxwellian(total_flux, temperature_ev, shift_ev, bins)
    real(dp), intent(in) :: total_flux, temperature_ev, shift_ev
    real(dp), intent(out) :: bins(outflow_spectrum_bins)
    real(dp) :: bin_edges(outflow_spectrum_bins + 1), upper_tail
    integer(i32) :: k

    bin_edges = outflow_spectrum_edges_ev()
    do k = 1_i32, outflow_spectrum_bins
      ! 最後のbinは1 keV以上の裾も数える。
      upper_tail = 0.0_dp
      if (k < outflow_spectrum_bins) upper_tail = exp(-max(bin_edges(k + 1) - shift_ev, 0.0_dp)/temperature_ev)
      bins(k) = total_flux*(exp(-max(bin_edges(k) - shift_ev, 0.0_dp)/temperature_ev) - upper_tail)
    end do
  end subroutine bin_shifted_half_maxwellian

  subroutine configure_zhao_fixture(app, alpha_deg)
    type(app_config), intent(out) :: app
    real(dp), intent(in), optional :: alpha_deg
    real(dp) :: resolved_alpha, inward_speed

    call default_app_config(app)
    resolved_alpha = 60.0_dp
    if (present(alpha_deg)) resolved_alpha = alpha_deg
    inward_speed = 4.68e5_dp*sin(resolved_alpha*acos(-1.0_dp)/180.0_dp)
    app%n_particle_species = 3_i32
    app%particle_species(1:3) = particle_species_spec()
    app%particle_species(1:3)%enabled = .true.
    app%particle_species(1)%species_key = 'electron'
    app%particle_species(1)%q_particle = -1.602176634e-19_dp
    app%particle_species(1)%m_particle = 9.1093837015e-31_dp
    app%particle_species(1)%temperature_k = 12.0_dp*kelvin_per_ev
    app%particle_species(1)%drift_velocity = 0.0_dp
    app%particle_species(2)%species_key = 'ion'
    app%particle_species(2)%q_particle = 1.602176634e-19_dp
    app%particle_species(2)%m_particle = 1.67262192369e-27_dp
    app%particle_species(2)%number_density_m3 = 8.7e6_dp
    app%particle_species(2)%drift_velocity = [0.0_dp, 0.0_dp, -inward_speed]
    ! 既知の根は冷たいイオンで解いたもの。温かいイオンは別のテストで調べる。
    app%particle_species(2)%temperature_k = 0.0_dp
    app%particle_species(3)%species_key = 'photoelectron'
    app%particle_species(3)%q_particle = -1.602176634e-19_dp
    app%particle_species(3)%m_particle = 9.1093837015e-31_dp
    app%particle_species(3)%temperature_k = 2.2_dp*kelvin_per_ev
    app%surface_current%model = 'zhao_stationary'
    app%surface_current%zhao_branch = 'auto'
    app%surface_current%electron_species = 'electron'
    app%surface_current%ion_species = 'ion'
    app%surface_current%photoelectron_species = 'photoelectron'
    app%surface_current%solar_elevation_deg = resolved_alpha
    app%surface_current%photoelectron_ref_density_m3 = 64.0e6_dp
    app%surface_current%reference_area_m2 = 2.0_dp
    app%surface_current%has_reference_area_m2 = .true.
  end subroutine configure_zhao_fixture

  subroutine assert_current_decomposition(current, label)
    type(surface_current_model_result_type), intent(in) :: current
    character(len=*), intent(in) :: label

    call assert_true(current%active .and. current%photoelectron_active, trim(label)//' model activity mismatch')
    call assert_true(current%electron_current_density_a_m2 < 0.0_dp, trim(label)//' electron current sign mismatch')
    call assert_true(current%ion_current_density_a_m2 > 0.0_dp, trim(label)//' ion current sign mismatch')
    call assert_true( &
      current%photoelectron_emission_current_density_a_m2 > 0.0_dp .and. &
      current%photoelectron_escape_current_density_a_m2 >= 0.0_dp .and. &
      current%photoelectron_return_current_density_a_m2 <= 0.0_dp, &
      trim(label)//' PE current signs mismatch' &
      )
    call assert_true( &
      all(current%species%has_absorbed_target) .and. &
      count(current%species%has_emission_target) == 1 .and. current%species(3)%has_emission_target .and. &
      count(current%species%has_escape_target) == 1 .and. current%species(3)%has_escape_target, &
      trim(label)//' current target routing mismatch' &
      )
    call assert_close_dp( &
      current%photoelectron_emission_current_density_a_m2 + &
      current%photoelectron_return_current_density_a_m2, &
      current%photoelectron_escape_current_density_a_m2, 1.0e-18_dp, &
      trim(label)//' PE emission/return/escape identity mismatch' &
      )
    call assert_close_dp( &
      current%net_current_density_a_m2, 0.0_dp, 1.0e-12_dp, &
      trim(label)//' stationary net current mismatch' &
      )
    call assert_true( &
      current%species(1)%absorbed_current_a < 0.0_dp .and. current%species(2)%absorbed_current_a > 0.0_dp .and. &
      current%species(3)%absorbed_current_a <= 0.0_dp .and. current%species(3)%emission_current_a > 0.0_dp .and. &
      current%species(3)%escaped_particle_current_a <= 0.0_dp, &
      trim(label)//' total-current channel signs mismatch' &
      )
  end subroutine assert_current_decomposition

  subroutine assert_kinetic_contract(current, electron_bottleneck_v, label)
    type(surface_current_model_result_type), intent(in) :: current
    real(dp), intent(in) :: electron_bottleneck_v
    character(len=*), intent(in) :: label

    call assert_true(trim(current%kinetic_contract) == 'zhao_barrier_v1', trim(label)//' kinetic contract mismatch')
    call assert_true( &
      count(current%species%has_inflow_kinetic_map) == 2 .and. all(current%species(1:2)%has_inflow_kinetic_map), &
      trim(label)//' ambient inflow map routing mismatch' &
      )
    call assert_equal_i32(current%kinetic_face, 6_i32, trim(label)//' kinetic map face must be z-high')
    ! 電子源はZhaoの準中性から解いた上流Maxwellian密度、イオン源は設定の太陽風密度。
    call assert_close_dp( &
      current%species(1)%inflow_reservoir_density_m3, current%ambient_electron_density_m3, &
      1.0e-12_dp*current%ambient_electron_density_m3, trim(label)//' electron reservoir density mismatch' &
      )
    call assert_close_dp( &
      current%species(2)%inflow_reservoir_density_m3, 8.7e6_dp, 1.0e-6_dp, &
      trim(label)//' ion reservoir density mismatch' &
      )
    ! Zhao モデルでは流入写像の access 電位と外部障壁の電位は同じ経路の極値電位。
    call assert_close_dp( &
      current%species(1)%kinetic_path_potential_v, electron_bottleneck_v, 1.0e-12_dp, &
      trim(label)//' electron path potential mismatch' &
      )
    call assert_close_dp( &
      current%species(1)%outflow_barrier_potential_v, electron_bottleneck_v, 1.0e-12_dp, &
      trim(label)//' electron barrier potential mismatch' &
      )
    call assert_close_dp( &
      current%species(2)%kinetic_path_potential_v, 0.0_dp, 1.0e-12_dp, &
      trim(label)//' ion path potential mismatch' &
      )
    call assert_true(all(current%species%has_outflow_kinetic_barrier), trim(label)//' outflow barrier routing mismatch')
    if (current%photoelectron_active) then
      call assert_close_dp( &
        current%species(3)%outflow_barrier_potential_v, electron_bottleneck_v, 1.0e-12_dp, &
        trim(label)//' PE barrier potential mismatch' &
        )
    end if
  end subroutine assert_kinetic_contract

  !> 夜側（-90 deg, pe_active=.false., kappa=4.5）の fixed_reservoir rarefaction で、SEE なしの深い Type C 根
  !! (-940.51 V) と Whipple SEE (delta_M=1.2) ありの空間電荷制限 Type A 根 (-488.46 V / 最小 -488.81 V) を検証し、
  !! 観測流出スペクトルからの更新で SEE が二重計上されないことを確認する。
  subroutine check_fixed_midnight_kappa_see()
    type(app_config) :: app
    type(surface_current_model_result_type) :: bare, see_init, see_refresh
    type(fixed_reservoir_matching_iteration) :: outer_bare, outer_see, outer_refresh
    type(irradiation_cell_contract_type) :: local_cell
    real(dp) :: see_spectrum(outflow_spectrum_bins), total_out_flux
    integer(i32) :: cell_status
    logical :: ok
    character(len=256) :: msg

    call default_app_config(app)
    app%sim%field_bc_mode = 'periodic2'
    app%sim%use_box = .true.
    app%sim%box_min = [0.0_dp, 0.0_dp, 0.0_dp]
    app%sim%box_max = [1.0_dp, 1.0_dp, 1.0e-3_dp]
    app%sim%bc_low = [bc_periodic, bc_periodic, bc_open]
    app%sim%bc_high = [bc_periodic, bc_periodic, bc_open]
    app%n_particle_species = 2_i32
    app%particle_species(1:2) = particle_species_spec()
    app%particle_species(1:2)%enabled = .true.
    app%particle_species(1)%species_key = 'electron'
    app%particle_species(1)%q_particle = -qe
    app%particle_species(1)%m_particle = 9.1093837015e-31_dp
    app%particle_species(1)%number_density_m3 = 8.7e6_dp
    app%particle_species(1)%temperature_k = 12.0_dp*kelvin_per_ev
    app%particle_species(1)%has_kappa = .true.
    app%particle_species(1)%kappa = 4.5_dp
    app%particle_species(1)%drift_velocity = [0.0_dp, 0.0_dp, 4.68e5_dp]
    app%particle_species(2)%species_key = 'ion'
    app%particle_species(2)%q_particle = qe
    app%particle_species(2)%m_particle = 1.67262192369e-27_dp
    app%particle_species(2)%number_density_m3 = 8.7e6_dp
    app%particle_species(2)%temperature_k = 0.0_dp
    app%particle_species(2)%drift_velocity = [0.0_dp, 0.0_dp, 4.68e5_dp]
    app%surface_current%model = 'fixed_reservoir'
    app%surface_current%fixed_reservoir_closure = 'rarefaction'
    app%surface_current%fixed_reservoir_branch = 'auto'
    app%surface_current%electron_species = 'electron'
    app%surface_current%ion_species = 'ion'
    app%surface_current%photoelectron_species = ''
    app%surface_current%solar_elevation_deg = -90.0_dp
    app%surface_current%photoelectron_source_scale = 0.0_dp
    app%surface_current%reference_area_m2 = 1.0_dp
    app%surface_current%has_reference_area_m2 = .true.

    call evaluate_surface_current_model(app, bare, fixed_outer=outer_bare, plane_height_m=1.0e-3_dp)
    call assert_true(bare%active .and. .not. bare%photoelectron_active, 'midnight bare kappa must be active without PE')
    call assert_true(trim(bare%outer_branch) == 'C', 'midnight bare kappa must select Type C')
    call assert_close_dp(bare%phi0_v, -940.51345_dp, 0.02_dp, 'midnight bare kappa wall potential')

    ! Whipple SEE 種を追加すると、初期根は空間電荷制限 Type A (-488.46 V / 最小 -488.81 V) になる。
    app%n_particle_species = 3_i32
    app%particle_species(3) = particle_species_spec()
    app%particle_species(3)%enabled = .true.
    app%particle_species(3)%species_key = 'secondary'
    app%particle_species(3)%source_mode = 'secondary_emission'
    app%particle_species(3)%q_particle = -qe
    app%particle_species(3)%m_particle = 9.1093837015e-31_dp
    app%particle_species(3)%temperature_k = 3.0_dp*kelvin_per_ev
    app%particle_species(1)%secondary_emission_enabled = .true.
    app%particle_species(1)%secondary_emission_model = 'whipple'
    app%particle_species(1)%secondary_emission_yield_max = 1.2_dp
    app%particle_species(1)%secondary_emission_energy_max_ev = 350.0_dp
    app%particle_species(1)%secondary_emission_target_idx = 3_i32
    app%surface_current%secondary_electron_species = 'secondary'

    call evaluate_surface_current_model(app, see_init, fixed_outer=outer_see, plane_height_m=1.0e-3_dp)
    call assert_true(see_init%active .and. .not. see_init%photoelectron_active, 'midnight SEE must stay pe_active=.false.')
    call assert_true(trim(see_init%outer_branch) == 'A', 'midnight kappa SEE must select space-charge-limited Type A')
    call assert_equal_i32(see_init%secondary_electron_species_idx, 3_i32, 'secondary species index')
    call assert_close_dp(see_init%phi0_v, -488.4567_dp, 0.05_dp, 'midnight kappa SEE plane potential near wall')
    call assert_close_dp(see_init%phi_m_v, -488.8128_dp, 0.05_dp, 'midnight kappa SEE potential minimum')
    call assert_true(see_init%phi_m_v < see_init%phi0_v, 'Type A minimum must lie below matching plane potential')
    call assert_close_dp(see_init%species(3)%outflow_barrier_potential_v, see_init%phi_m_v, 1.0e-12_dp, &
                         'secondary electron outflow barrier must sit at phi_m')

    ! 観測流出スペクトルからの更新では、表面 SEE を二重計上せず、観測された外向き束だけで解く。
    total_out_flux = see_init%outer_photoelectron_flux_m2_s
    call bin_shifted_half_maxwellian(total_out_flux, 3.0_dp, 0.0_dp, see_spectrum)
    call resolve_irradiation_cell_contract(app, local_cell, cell_status, msg)
    call assert_equal_i32(cell_status, irradiation_cell_ok, 'midnight cell contract: '//trim(msg))
    call solve_fixed_outflow_closure(app, total_out_flux, 3.0_dp, 'A', see_refresh, ok, msg, &
                                     outer_spectrum_m2_s=see_spectrum, cell=local_cell, outer=outer_refresh)
    call assert_true(ok, 'midnight SEE outflow refresh must succeed: '//trim(msg))
    call assert_true(trim(see_refresh%outer_branch) == 'A', 'refreshed midnight SEE root must stay Type A')
    call assert_close_dp(see_refresh%phi0_v, see_init%phi0_v, 0.25_dp, &
                         'outflow refresh must stay near initial Type A root without double-counting SEE')
    call assert_close_dp(see_refresh%phi_m_v, see_init%phi_m_v, 0.25_dp, &
                         'outflow refresh minimum must match initial Type A minimum')
  end subroutine check_fixed_midnight_kappa_see

end program test_surface_current_model
