!> 同一凍結場で SEE を追跡し、収支・世代上限・OpenMP 再現性を検証する。
program test_simulator_secondary_emission
!$ use omp_lib
  use bem_kinds, only: dp, i32, i64
  use bem_constants, only: qe, kelvin_per_ev
  use bem_types, only: mesh_type, sim_stats, injection_state, bc_open, bc_periodic
  use bem_app_config, only: app_config, default_app_config, species_from_defaults, seed_particles_from_config, &
                            particle_inflow_reservoir
  use bem_mesh, only: init_mesh, prepare_periodic2_collision_mesh
  use bem_simulator, only: run_absorption_insulator
  use bem_charge_ledger, only: charge_ledger_type
  use test_support, only: test_init, test_begin, test_end, test_summary, assert_true, assert_close_dp
  implicit none
  type(app_config) :: cfg
  type(mesh_type) :: mesh
  type(sim_stats) :: stats, replay_stats
  type(charge_ledger_type) :: ledger, replay_ledger
  real(dp) :: reference_charge(2)
  integer :: path, team_size
  logical :: openmp_built

  call test_init(4)
  call test_begin('constant_two_beam_charge_ledger_both_absorption_paths')
  do path = 1, 2
    call fixture(cfg, mesh)
    call ledger%init(2_i32)
    if (path == 2) cfg%sim%box_min(3) = -1.0e-8_dp
    call seed_particles_from_config(cfg)
    call run_absorption_insulator(mesh, cfg, stats, charge_ledger=ledger)
    call assert_true(ledger%absorbed_count(1) == 32_i64, 'every primary must hit the plane')
    call assert_true(ledger%emitted_count(2) == 64_i64, 'one constant-yield-2 hit must create two SEE macros')
    call assert_close_dp(ledger%emitted_from_surface(2), 2.0_dp*ledger%absorbed_on_surface(1), &
                         1.0e-30_dp, 'secondary weight must equal incident weight')
    call assert_close_dp(sum(mesh%q_elem), sum(ledger%absorbed_on_surface) - sum(ledger%emitted_from_surface), &
                         1.0e-29_dp, 'absorption, reaction emission, and reabsorption close surface charge')
    call assert_true(ledger%injected_count(2) == 0_i64, 'SEE must be emitted, not a remote source')
    call assert_true(stats%processed_particles == 96_i64, 'SEE must be tracked in the same batch')
    call assert_true(stats%secondary_emission_count == 64_i64, 'summary emitted count')
    call assert_close_dp(stats%secondary_emitted_charge_c + sum(mesh%q_elem) - sum(ledger%absorbed_on_surface), &
                         0.0_dp, 1.0e-29_dp, 'reaction charge plus emitted particle charge must vanish')
  end do
  call test_end()

  call test_begin('counter_reproducibility_across_thread_counts_and_schedules')
  call fixture(cfg, mesh)
  call ledger%init(2_i32)
  cfg%particle_species(1)%secondary_emission_const_yield = 1.37_dp
!$ call omp_set_dynamic(.false.)
!$ call omp_set_num_threads(1)
!$ call omp_set_schedule(omp_sched_static, 1)
  call seed_particles_from_config(cfg)
  call run_absorption_insulator(mesh, cfg, stats, charge_ledger=ledger)
  reference_charge = mesh%q_elem
  call fixture(cfg, mesh)
  cfg%particle_species(1)%secondary_emission_const_yield = 1.37_dp
!$ call omp_set_num_threads(4)
!$ call omp_set_schedule(omp_sched_dynamic, 1)
  ! The replay is only a parallel check if the runtime really grants a four-thread team (OMP_THREAD_LIMIT or
  ! a serial build would silently turn it into a second serial run).
  team_size = 1
  openmp_built = .false.
!$ openmp_built = .true.
  !$omp parallel shared(team_size)
  !$omp single
!$ team_size = omp_get_num_threads()
  !$omp end single
  !$omp end parallel
  if (openmp_built) then
    call assert_true(team_size == 4, 'four-thread replay did not get a four-thread OpenMP team')
  else
    write (*, '(a)', advance='no') '(serial build: thread-count replay not exercised) '
  end if
  call seed_particles_from_config(cfg)
  call run_absorption_insulator(mesh, cfg, replay_stats, charge_ledger=replay_ledger)
  call assert_true(stats%secondary_emission_count == replay_stats%secondary_emission_count, 'rounding replay')
  call assert_true(all(ledger%absorbed_count == replay_ledger%absorbed_count), 'reabsorption replay')
  call assert_true(all(ledger%escaped_count == replay_ledger%escaped_count), 'escape replay')
  call assert_true(all(abs(mesh%q_elem - reference_charge) < 1.0e-29_dp), 'surface charge replay')
  call test_end()

  call test_begin('generation_cap_does_not_deposit_unemitted_reaction_charge')
  call fixture(cfg, mesh)
  call ledger%init(2_i32)
  cfg%secondary_emission_max_generations = 1_i32
  cfg%sim%e0 = [0.0_dp, 0.0_dp, 1.0e5_dp]
  cfg%particle_species(2)%secondary_emission_enabled = .true.
  cfg%particle_species(2)%secondary_emission_model = 'constant'
  cfg%particle_species(2)%secondary_emission_const_yield = 1.0_dp
  cfg%particle_species(2)%secondary_emission_target_idx = 2_i32
  call seed_particles_from_config(cfg)
  call run_absorption_insulator(mesh, cfg, stats, charge_ledger=ledger)
  call assert_true(stats%secondary_generation_capped_count > 0_i64, 'returned secondaries must hit the generation cap')
  call assert_true(ledger%emitted_count(2) == 64_i64, 'capped tertiary electrons must not be emitted')
  call assert_close_dp(sum(mesh%q_elem), sum(ledger%absorbed_on_surface) - sum(ledger%emitted_from_surface), &
                       1.0e-29_dp, 'generation-capped reaction charge conservation')
  call test_end()

  call test_begin('night_kappa_see_fixed_reservoir_rarefaction_end_to_end')
  call check_night_kappa_see_rarefaction()
  call test_end()
  call test_summary()
contains

  !> 夜側 kappa=4.5 + Whipple SEE + fixed_reservoir rarefaction を 1 スレッドで通し、
  !! SEE 放出・空間電荷制限 Type A 外部根・outflow refresh・表面電荷収支を検証する。
  subroutine check_night_kappa_see_rarefaction()
    type(app_config) :: app
    type(mesh_type) :: plate
    type(sim_stats) :: night_stats
    type(injection_state) :: inj_state
    type(charge_ledger_type) :: night_ledger
    real(dp), parameter :: width = 1.0e-4_dp, height = 1.0e-3_dp
    real(dp) :: triangles(3, 3, 2)
    integer :: s

    triangles(:, 1, 1) = [0.0_dp, 0.0_dp, 2.0e-6_dp]
    triangles(:, 2, 1) = [width, 0.0_dp, 2.0e-6_dp]
    triangles(:, 3, 1) = [0.0_dp, width, 2.0e-6_dp]
    triangles(:, 1, 2) = [width, 0.0_dp, 2.0e-6_dp]
    triangles(:, 2, 2) = [width, width, 2.0e-6_dp]
    triangles(:, 3, 2) = [0.0_dp, width, 2.0e-6_dp]
    call init_mesh(plate, triangles(:, 1, :), triangles(:, 2, :), triangles(:, 3, :))
    plate%elem_vacuum_sign = 1_i32

    call default_app_config(app)
    app%write_output = .false.
    app%sim%batch_count = 2_i32
    app%sim%batch_duration = 0.5_dp
    app%sim%dt = 1.0e-11_dp
    app%sim%max_step = 40000_i32
    app%sim%solver%method = 'fmm'
    app%sim%field_bc_mode = 'periodic2'
    app%sim%periodic%image_layers = 1_i32
    app%sim%periodic%far_correction = 'none'
    app%sim%use_box = .true.
    app%sim%box_min = [0.0_dp, 0.0_dp, 0.0_dp]
    app%sim%box_max = [width, width, height]
    app%sim%bc_low = [bc_periodic, bc_periodic, bc_open]
    app%sim%bc_high = [bc_periodic, bc_periodic, bc_open]
    app%surface_current%model = 'fixed_reservoir'
    app%surface_current%fixed_reservoir_closure = 'rarefaction'
    app%surface_current%fixed_reservoir_branch = 'auto'
    app%surface_current%electron_species = 'solar_wind_electron'
    app%surface_current%ion_species = 'solar_wind_ion'
    app%surface_current%photoelectron_species = ''
    app%surface_current%secondary_electron_species = 'secondary_electron'
    app%surface_current%solar_elevation_deg = -90.0_dp
    app%surface_current%photoelectron_source_scale = 0.0_dp
    app%surface_current%outflow_refresh_batches = 1_i32
    app%surface_current%include_reflected_electrons = .false.

    app%n_particle_species = 3_i32
    do s = 1, 3
      app%particle_species(s) = species_from_defaults()
      app%particle_species(s)%drift_velocity = 0.0_dp
    end do
    app%particle_species(1)%species_key = 'solar_wind_electron'
    app%particle_species(1)%q_particle = -qe
    app%particle_species(1)%m_particle = 9.1093837015e-31_dp
    app%particle_species(1)%number_density_m3 = 8.7e6_dp
    app%particle_species(1)%temperature_k = 12.0_dp*kelvin_per_ev
    app%particle_species(1)%has_kappa = .true.
    app%particle_species(1)%kappa = 4.5_dp
    app%particle_species(1)%drift_velocity(3) = 4.68e5_dp
    app%particle_species(1)%boundary_inflow_high(3) = particle_inflow_reservoir
    app%particle_species(1)%has_target_macro_particles_per_batch = .true.
    app%particle_species(1)%target_macro_particles_per_batch = 120_i32
    app%particle_species(1)%surface_charge_closure = 'fixed_current'
    app%particle_species(1)%secondary_emission_enabled = .true.
    app%particle_species(1)%secondary_emission_model = 'whipple'
    app%particle_species(1)%secondary_emission_yield_max = 1.2_dp
    app%particle_species(1)%secondary_emission_energy_max_ev = 350.0_dp
    app%particle_species(1)%secondary_emission_target_idx = 3_i32

    app%particle_species(2)%species_key = 'solar_wind_ion'
    app%particle_species(2)%q_particle = qe
    app%particle_species(2)%m_particle = 1.67262192369e-27_dp
    app%particle_species(2)%number_density_m3 = 8.7e6_dp
    app%particle_species(2)%temperature_k = 0.0_dp
    app%particle_species(2)%drift_velocity(3) = 4.68e5_dp
    app%particle_species(2)%boundary_inflow_high(3) = particle_inflow_reservoir
    app%particle_species(2)%has_target_macro_particles_per_batch = .true.
    app%particle_species(2)%target_macro_particles_per_batch = 120_i32
    app%particle_species(2)%surface_charge_closure = 'fixed_current'

    app%particle_species(3)%species_key = 'secondary_electron'
    app%particle_species(3)%source_mode = 'secondary_emission'
    app%particle_species(3)%q_particle = -qe
    app%particle_species(3)%m_particle = 9.1093837015e-31_dp
    app%particle_species(3)%temperature_k = 3.0_dp*kelvin_per_ev

!$  call omp_set_dynamic(.false.)
!$  call omp_set_num_threads(1)
    allocate (inj_state%macro_residual(3), inj_state%boundary_macro_residual(6, 3))
    inj_state%macro_residual = 0.0_dp
    inj_state%boundary_macro_residual = 0.0_dp
    call prepare_periodic2_collision_mesh(plate, app%sim)
    call night_ledger%init(3_i32)
    call seed_particles_from_config(app)
    call run_absorption_insulator(plate, app, night_stats, inject_state=inj_state, charge_ledger=night_ledger)
    call assert_true(night_stats%secondary_emission_count > 0_i64, 'night kappa electrons must emit Whipple SEE')
    call assert_true(trim(night_stats%matching_plane%outer_branch) == 'A', &
                     'night kappa SEE rarefaction must remain on Type A branch')
    call assert_true(night_stats%matching_plane%iterations >= 2_i32, &
                     'outflow refresh must accept at least one night SEE update')
    call assert_close_dp(night_stats%matching_plane%phi_v, -488.5_dp, 15.0_dp, &
                         'night kappa SEE matching-plane potential must stay near space-charge-limited root')
  end subroutine check_night_kappa_see_rarefaction
  subroutine fixture(app, plate)
    type(app_config), intent(out) :: app
    type(mesh_type), intent(out) :: plate
    real(dp) :: triangles(3, 3, 2)
    triangles(:, 1, 1) = [-0.5_dp, -0.5_dp, 0.0_dp]
    triangles(:, 2, 1) = [0.5_dp, -0.5_dp, 0.0_dp]
    triangles(:, 3, 1) = [0.5_dp, 0.5_dp, 0.0_dp]
    triangles(:, 1, 2) = [-0.5_dp, -0.5_dp, 0.0_dp]
    triangles(:, 2, 2) = [0.5_dp, 0.5_dp, 0.0_dp]
    triangles(:, 3, 2) = [-0.5_dp, 0.5_dp, 0.0_dp]
    call init_mesh(plate, triangles(:, 1, :), triangles(:, 2, :), triangles(:, 3, :))
    plate%elem_vacuum_sign = 1_i32
    call default_app_config(app)
    app%write_output = .false.
    app%sim%solver%method = 'direct'
    app%sim%use_box = .true.
    app%sim%box_min = [-0.5_dp, -0.5_dp, -0.01_dp]
    app%sim%box_max = [0.5_dp, 0.5_dp, 1.0e-4_dp]
    app%sim%dt = 1.0e-11_dp
    app%sim%max_step = 2000_i32
    app%n_particle_species = 2_i32
    app%particle_species(1) = species_from_defaults()
    app%particle_species(1)%species_key = 'incident'
    app%particle_species(1)%npcls_per_step = 32_i32
    app%particle_species(1)%temperature_k = 0.0_dp
    app%particle_species(1)%pos_low = [-0.05_dp, -0.05_dp, 5.0e-7_dp]
    app%particle_species(1)%pos_high = [0.05_dp, 0.05_dp, 5.0e-7_dp]
    app%particle_species(1)%drift_velocity = [0.0_dp, 0.0_dp, -1.0e6_dp]
    app%particle_species(1)%secondary_emission_enabled = .true.
    app%particle_species(1)%secondary_emission_model = 'constant'
    app%particle_species(1)%secondary_emission_const_yield = 2.0_dp
    app%particle_species(1)%secondary_emission_target_idx = 2_i32
    app%particle_species(2) = species_from_defaults()
    app%particle_species(2)%species_key = 'secondary'
    app%particle_species(2)%source_mode = 'secondary_emission'
    app%particle_species(2)%temperature_k = 2.0_dp*kelvin_per_ev
  end subroutine fixture
end program test_simulator_secondary_emission
