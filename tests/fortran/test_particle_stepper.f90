!> 粒子ステップ候補の外部電場加算と空間電場の時間精度を検証する。
program test_particle_stepper
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use bem_irradiation_cell_contract, only: irradiation_cell_contract_type
  use bem_kinds, only: dp, i32, i64
  use bem_types, only: mesh_type, sim_config, bc_open, bc_reflect, bc_periodic, bc_redistributed_reflect
  use bem_mesh, only: init_mesh
  use bem_panel_surface_sides, only: resolve_panel_surface_sides, panel_surface_side_ok
  use bem_electrostatic_snapshot, only: electrostatic_snapshot_type, &
                                        eval_snapshot_local_e, eval_snapshot_local_phi
  use bem_external_boundary_contract, only: external_boundary_contract_type
  use bem_pusher, only: boris_push
  use bem_particle_stepper, only: build_particle_step_candidate, advance_particle_step, &
                                  advance_particle_step_upper_panel_fourier, &
                                  resolve_particle_boundary_candidate, particle_step_result, &
                                  particle_substep_needs_halving, particle_substep_energy_floor_j
  use bem_status_codes, only: particle_step_ok, particle_step_invalid_boundary, particle_step_multiple_box_events
  use bem_counter_rng, only: counter_uniforms
  use test_support, only: test_init, test_begin, test_end, test_summary, assert_true, assert_close_dp, assert_allclose_1d
  implicit none

  call test_init(33)

  call test_begin('uniform_e0_included_once')
  call test_uniform_e0_included_once()
  call test_end()

  call test_begin('charged_mesh_second_order_convergence')
  call test_charged_mesh_second_order_convergence()
  call test_end()

  call test_begin('midpoint_field_sample_before_box_exit')
  call test_midpoint_field_sample_before_box_exit()
  call test_end()

  call test_begin('charged_panel_box_edge_crossing_absorbs')
  call test_charged_panel_box_edge_crossing_absorbs()
  call test_end()

  call test_begin('advance_no_crossing_fast_path')
  call test_advance_no_crossing_fast_path()
  call test_end()

  call test_begin('advance_mesh_before_box_absorbs')
  call test_advance_mesh_before_box_absorbs()
  call test_end()

  call test_begin('advance_mesh_box_tie_absorbs')
  call test_advance_mesh_box_tie_absorbs()
  call test_end()

  call test_begin('advance_box_before_mesh_escapes')
  call test_advance_box_before_mesh_escapes()
  call test_end()

  call test_begin('advance_reflected_remainder_absorbs')
  call test_advance_reflected_remainder_absorbs()
  call test_end()

  call test_begin('advance_redistributed_reflect_is_counter_deterministic')
  call test_advance_redistributed_reflect_is_counter_deterministic()
  call test_end()

  call test_begin('advance_redistributed_reflect_samples_face_without_axis_correlation')
  call test_redistributed_reflect_face_statistics()
  call test_end()

  call test_begin('advance_periodic_remainder')
  call test_advance_periodic_remainder()
  call test_end()

  call test_begin('advance_periodic_remainder_absorbs')
  call test_advance_periodic_remainder_absorbs()
  call test_end()

  call test_begin('pure_b_periodic_preserves_energy')
  call test_pure_b_periodic_preserves_energy()
  call test_end()

  call test_begin('pure_b_reflect_preserves_energy')
  call test_pure_b_reflect_preserves_energy()
  call test_end()

  call test_begin('strong_b_boundary_velocity_follows_outward_chord')
  call test_strong_b_boundary_velocity_follows_outward_chord()
  call test_end()

  call test_begin('constant_e_boundary_speed_matches_snapped_work')
  call test_constant_e_boundary_speed_matches_snapped_work()
  call test_end()

  call test_begin('advance_corner_reflection')
  call test_advance_corner_reflection()
  call test_end()

  call test_begin('advance_two_periodic_events')
  call test_advance_two_periodic_events()
  call test_end()

  call test_begin('advance_three_reflect_events')
  call test_advance_three_reflect_events()
  call test_end()

  call test_begin('advance_eight_reflect_events')
  call test_advance_eight_reflect_events()
  call test_end()

  call test_begin('advance_nine_periodic_events_subdivides')
  call test_advance_nine_periodic_events_subdivides()
  call test_end()

  call test_begin('periodic_subdivision_uses_distinct_barrier_return_draws')
  call test_periodic_subdivision_uses_distinct_barrier_return_draws()
  call test_end()

  call test_begin('advance_ninth_box_event_fails')
  call test_advance_ninth_box_event_fails()
  call test_end()

  call test_begin('upper_fourier_retry_completes_above_mesh')
  call test_upper_fourier_retry_completes_above_mesh()
  call test_end()

  call test_begin('upper_fourier_retry_rejects_barrier_below_mesh_top')
  call test_upper_fourier_retry_rejects_barrier_below_mesh_top()
  call test_end()

  call test_begin('species_barrier_override_is_face_local')
  call test_species_barrier_override_is_face_local()
  call test_end()

  call test_begin('species_barrier_return_is_cell_uniform')
  call test_species_barrier_return_is_cell_uniform()
  call test_end()

  call test_begin('species_barrier_cell_uniform_return_conserves_energy')
  call test_species_barrier_cell_uniform_return_conserves_energy()
  call test_end()

  call test_begin('species_barrier_corner_ordinary_open_escapes')
  call test_species_barrier_corner_ordinary_open_escapes()
  call test_end()

  call test_begin('species_barrier_corner_redistribution_with_counter')
  call test_species_barrier_corner_redistribution_with_counter()
  call test_end()

  call test_begin('advance_invalid_boundary_status_namespace')
  call test_advance_invalid_boundary_status_namespace()
  call test_end()

  call test_begin('substep_halving_criterion')
  call test_substep_halving_criterion()
  call test_end()

  call test_summary()

contains

  !> 半分化の判定: 場の相対変化が閾値を超え、かつ step の仕事が 1e-4 eV の下限を超える荷電粒子だけを半分にする。
  subroutine test_substep_halving_criterion()
    real(dp) :: e_ref(3), e_mid(3), x0(3), x1(3)

    e_ref = [0.0_dp, 0.0_dp, 1.0e5_dp]
    e_mid = [0.0_dp, 0.0_dp, 1.5e5_dp]
    x0 = 0.0_dp
    x1 = [0.0_dp, 0.0_dp, 1.0e-5_dp]
    call assert_true(particle_substep_needs_halving(e_mid, e_ref, -1.602176634e-19_dp, x0, x1, 0.2_dp), &
                     'a 50% field change over 10 um at 1e5 V/m must halve the step')
    call assert_true(.not. particle_substep_needs_halving(e_mid, e_ref, -1.602176634e-19_dp, x0, x1, 0.6_dp), &
                     'a change below the configured fraction must keep the step')
    ! 5 V/m over 10 um is 5e-5 eV of work, below the 1e-4 eV floor, although the relative change is 50%.
    call assert_true(.not. particle_substep_needs_halving(1.5e-4_dp*e_ref, 1.0e-4_dp*e_ref, -1.602176634e-19_dp, &
                                                          x0, x1, 0.2_dp), &
                     'a large relative change whose work is below the floor must keep the step')
    call assert_true(.not. particle_substep_needs_halving(e_mid, e_ref, 0.0_dp, x0, x1, 0.2_dp), &
                     'an uncharged particle never halves')
    call assert_close_dp(particle_substep_energy_floor_j, 1.0e-4_dp*1.602176634e-19_dp, 0.0_dp, 'floor is 1e-4 eV')
  end subroutine test_substep_halving_criterion

  subroutine test_uniform_e0_included_once()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver = electrostatic_snapshot_type()
    real(dp) :: position_new(3), velocity_new(3)

    call init_single_element_mesh(mesh, 0.0d0)
    sim = sim_config()
    sim%solver%method = 'direct'
    sim%solver%normalization = 'si'
    sim%e0 = [1.0d0, 0.0d0, 0.0d0]
    call field_solver%init(mesh, sim)
    call field_solver%refresh(mesh)

    call build_particle_step_candidate( &
      mesh, sim, field_solver, [0.0d0, 0.0d0, 0.0d0], &
      [0.0d0, 0.0d0, 0.0d0], [0.0d0, 0.0d0, 0.0d0], &
      2.0d0, 1.0d0, 0.5d0, position_new, velocity_new &
      )

    call assert_allclose_1d( &
      velocity_new, [1.0d0, 0.0d0, 0.0d0], 0.0d0, &
      'uniform e0 should accelerate the candidate exactly once' &
      )
    call assert_allclose_1d( &
      position_new, [0.25d0, 0.0d0, 0.0d0], 0.0d0, &
      'uniform e0 candidate displacement should use same-time states' &
      )
  end subroutine test_uniform_e0_included_once

  subroutine test_charged_mesh_second_order_convergence()
    integer(i32), parameter :: nstep_values(3) = [4_i32, 8_i32, 16_i32]
    integer(i32), parameter :: reference_nstep = 256_i32
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver = electrostatic_snapshot_type()
    integer(i32) :: refinement
    real(dp) :: position(3), velocity(3), reference_position(3), reference_velocity(3)
    real(dp) :: position_error(3), error_ratio(2)

    call init_single_element_mesh(mesh, 1.0d-10)
    sim = sim_config()
    sim%solver%method = 'direct'
    sim%solver%normalization = 'si'
    sim%e0 = 0.0d0
    call field_solver%init(mesh, sim)
    call field_solver%refresh(mesh)

    call integrate_candidate( &
      mesh, sim, field_solver, reference_nstep, reference_position, reference_velocity &
      )
    do refinement = 1_i32, 3_i32
      call integrate_candidate( &
        mesh, sim, field_solver, nstep_values(refinement), position, velocity &
        )
      position_error(refinement) = sqrt(sum((position - reference_position)**2))
    end do
    error_ratio = position_error(:2)/position_error(2:)

    call assert_true(all(ieee_is_finite(position_error)), 'charged-mesh position errors must be finite')
    call assert_true(all(position_error > 0.0d0), 'charged-mesh position errors must be positive')
    call assert_true( &
      position_error(1) > position_error(2) .and. position_error(2) > position_error(3), &
      'charged-mesh position errors must decrease under refinement' &
      )
    call assert_true(all(ieee_is_finite(error_ratio)), 'charged-mesh position error ratios must be finite')
    call assert_true(error_ratio(1) >= 3.2d0, 'dt to dt/2 charged-mesh position error ratio must be at least 3.2')
    call assert_true(error_ratio(2) >= 3.2d0, 'dt/2 to dt/4 charged-mesh position error ratio must be at least 3.2')
  end subroutine test_charged_mesh_second_order_convergence

  subroutine test_midpoint_field_sample_before_box_exit()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver = electrostatic_snapshot_type()
    real(dp) :: electric_field(3), expected_position(3), expected_velocity(3)
    real(dp) :: actual_position(3), actual_velocity(3)
    real(dp), parameter :: x0(3) = [0.2_dp, 0.2_dp, 0.9_dp]
    real(dp), parameter :: v0(3) = [0.0_dp, 0.0_dp, 0.4_dp]

    call init_single_element_mesh(mesh, 1.0d-10)
    sim = sim_config()
    sim%solver%method = 'direct'
    sim%solver%normalization = 'si'
    sim%use_box = .true.
    sim%box_min = [0.0_dp, 0.0_dp, 0.0_dp]
    sim%box_max = [1.0_dp, 1.0_dp, 1.0_dp]
    call field_solver%init(mesh, sim)
    call field_solver%refresh(mesh)

    ! The ballistic path first reaches z-high at z=1; its in-box midpoint is z=0.95.
    call eval_snapshot_local_e(field_solver, mesh, [0.2_dp, 0.2_dp, 0.95_dp], electric_field)
    call boris_push(x0, v0, 1.0_dp, 1.0_dp, 1.0_dp, electric_field, 0.0_dp*v0, expected_position, expected_velocity)
    call build_particle_step_candidate( &
      mesh, sim, field_solver, 0.0_dp*v0, x0, v0, 1.0_dp, 1.0_dp, 1.0_dp, actual_position, actual_velocity &
      )

    call assert_allclose_1d(actual_position, expected_position, 1.0e-14_dp, 'in-box midpoint position mismatch')
    call assert_allclose_1d(actual_velocity, expected_velocity, 1.0e-14_dp, 'in-box midpoint velocity mismatch')
  end subroutine test_midpoint_field_sample_before_box_exit

  subroutine test_charged_panel_box_edge_crossing_absorbs()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: snapshot
    type(particle_step_result) :: result
    real(dp) :: a(3, 1), b(3, 1), c(3, 1), x1(3), v1(3), sampled_e(3)
    real(dp), parameter :: x0(3) = [1.0e-5_dp, 0.001_dp, 1.0e-5_dp]
    real(dp), parameter :: v0(3) = [-1.0e6_dp, 0.0_dp, -1.0e6_dp]
    integer(i32) :: status
    character(len=128) :: message

    a(:, 1) = [0.0_dp, 0.0_dp, 0.0_dp]
    b(:, 1) = [0.002_dp, 0.002_dp, 0.0_dp]
    c(:, 1) = [0.0_dp, 0.002_dp, 0.0_dp]
    call init_mesh(mesh, a, b, c, q0=[1.0e-15_dp])
    call resolve_panel_surface_sides(mesh, 'normal_plus', status, message)
    call assert_true(status == panel_surface_side_ok, 'corner fixture surface side must resolve')
    sim = sim_config()
    sim%solver%method = 'direct'
    sim%use_box = .true.
    sim%box_min = [0.0_dp, 0.0_dp, 0.0_dp]
    sim%box_max = [0.04_dp, 0.04_dp, 0.07_dp]
    call snapshot%init(mesh, sim)
    call snapshot%refresh(mesh)
    ! A neutral probe follows the exact straight path, but still samples the charged panel.
    call build_particle_step_candidate(mesh, sim, snapshot, 0.0_dp*v0, x0, v0, 0.0_dp, 1.0_dp, &
                                       2.0e-10_dp, x1, v1, sampled_e)
    call assert_true(all(ieee_is_finite(sampled_e)), 'field before the box edge must be finite')
    call assert_true(norm2(sampled_e) > 0.0_dp, 'charged panel field must still be sampled')
    call advance_particle_step(mesh, sim, snapshot, 0.0_dp*v0, x0, v0, 0.0_dp, 1.0_dp, 2.0e-10_dp, result, &
                               cell=irradiation_cell_contract_type())
    call assert_true(result%status == particle_step_ok, 'box-edge crossing must resolve')
    call assert_true(result%absorbed .and. .not. result%escaped_boundary, 'mesh/box tie must absorb')
    call assert_allclose_1d(result%x, [0.0_dp, 0.001_dp, 0.0_dp], 1.0e-14_dp, 'edge impact position mismatch')
  end subroutine test_charged_panel_box_edge_crossing_absorbs

  subroutine integrate_candidate(mesh, sim, field_solver, nstep, position, velocity)
    type(mesh_type), intent(in) :: mesh
    type(sim_config), intent(in) :: sim
    type(electrostatic_snapshot_type), intent(inout) :: field_solver
    integer(i32), intent(in) :: nstep
    real(dp), intent(out) :: position(3), velocity(3)
    integer(i32) :: step
    real(dp) :: dt, position_new(3), velocity_new(3)

    dt = 1.0d0/real(nstep, dp)
    position = [1.0d0, 0.25d0, 0.1d0]
    velocity = [0.1d0, -0.2d0, 0.05d0]
    do step = 1_i32, nstep
      call build_particle_step_candidate( &
        mesh, sim, field_solver, [0.0d0, 0.0d0, 0.0d0], &
        position, velocity, 1.0d0, 1.0d0, dt, position_new, velocity_new &
        )
      position = position_new
      velocity = velocity_new
    end do
  end subroutine integrate_candidate

  subroutine init_single_element_mesh(mesh, charge)
    type(mesh_type), intent(out) :: mesh
    real(dp), intent(in) :: charge
    real(dp) :: vertex0(3, 1), vertex1(3, 1), vertex2(3, 1), element_charge(1)
    integer(i32) :: status
    character(len=128) :: message

    vertex0(:, 1) = [-1.0d0, -1.0d0, 0.0d0]
    vertex1(:, 1) = [2.0d0, -1.0d0, 0.0d0]
    vertex2(:, 1) = [-1.0d0, 2.0d0, 0.0d0]
    element_charge(1) = charge
    call init_mesh(mesh, vertex0, vertex1, vertex2, q0=element_charge)
    call resolve_panel_surface_sides(mesh, 'normal_plus', status, message)
    if (status /= panel_surface_side_ok) error stop 'single-element panel side setup failed: '//trim(message)
  end subroutine init_single_element_mesh

  subroutine init_x_plane_mesh(mesh, x_plane)
    type(mesh_type), intent(out) :: mesh
    real(dp), intent(in) :: x_plane
    real(dp) :: vertex0(3, 1), vertex1(3, 1), vertex2(3, 1), element_charge(1)
    integer(i32) :: status
    character(len=128) :: message

    vertex0(:, 1) = [x_plane, -10.0_dp, -10.0_dp]
    vertex1(:, 1) = [x_plane, 10.0_dp, -10.0_dp]
    vertex2(:, 1) = [x_plane, 0.0_dp, 10.0_dp]
    element_charge = 0.0_dp
    call init_mesh(mesh, vertex0, vertex1, vertex2, q0=element_charge)
    call resolve_panel_surface_sides(mesh, 'normal_plus', status, message)
    if (status /= panel_surface_side_ok) error stop 'x-plane panel side setup failed: '//trim(message)
  end subroutine init_x_plane_mesh

  subroutine init_box_stepper(mesh, sim, field_solver, mesh_x)
    type(mesh_type), intent(out) :: mesh
    type(sim_config), intent(out) :: sim
    type(electrostatic_snapshot_type), intent(out) :: field_solver
    real(dp), intent(in) :: mesh_x

    call init_x_plane_mesh(mesh, mesh_x)
    sim = sim_config()
    sim%solver%method = 'direct'
    sim%solver%normalization = 'si'
    sim%use_box = .true.
    sim%box_min = [0.0_dp, 0.0_dp, 0.0_dp]
    sim%box_max = [1.0_dp, 1.0_dp, 1.0_dp]
    call field_solver%init(mesh, sim)
    call field_solver%refresh(mesh)
  end subroutine init_box_stepper

  subroutine init_upper_retry_stepper(mesh, sim, field_solver, source_z)
    type(mesh_type), intent(out) :: mesh
    type(sim_config), intent(out) :: sim
    type(electrostatic_snapshot_type), intent(out) :: field_solver
    real(dp), intent(in) :: source_z
    real(dp) :: vertex0(3, 1), vertex1(3, 1), vertex2(3, 1), element_charge(1)
    integer(i32) :: status
    character(len=128) :: message

    vertex0(:, 1) = [10.0_dp, 10.0_dp, source_z]
    vertex1(:, 1) = [11.0_dp, 10.0_dp, source_z]
    vertex2(:, 1) = [10.0_dp, 11.0_dp, source_z]
    element_charge = 0.0_dp
    call init_mesh(mesh, vertex0, vertex1, vertex2, q0=element_charge)
    call resolve_panel_surface_sides(mesh, 'normal_plus', status, message)
    if (status /= panel_surface_side_ok) error stop 'upper retry panel side setup failed: '//trim(message)
    sim = sim_config()
    sim%solver%method = 'direct'
    sim%solver%normalization = 'si'
    sim%use_box = .true.
    sim%box_min = [0.0_dp, 0.0_dp, 0.0_dp]
    sim%box_max = [1.0_dp, 1.0_dp, 1.0_dp]
    call field_solver%init(mesh, sim)
    call field_solver%refresh(mesh)
    call field_solver%upper_fourier_plan%build(mesh, 1.0_dp, 1.0_dp, 2_i32)
    field_solver%use_upper_panel_fourier_retry = .true.
  end subroutine init_upper_retry_stepper

  subroutine test_advance_no_crossing_fast_path()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result

    call init_box_stepper(mesh, sim, field_solver, 10.0_dp)
    call advance_particle_step( &
      mesh, sim, field_solver, 0.0_dp*[1.0_dp, 1.0_dp, 1.0_dp], &
      [0.2_dp, 0.2_dp, 0.2_dp], [0.1_dp, 0.0_dp, 0.0_dp], 0.0_dp, 1.0_dp, 1.0_dp, result, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(result%status == particle_step_ok, 'no-crossing step status mismatch')
    call assert_allclose_1d(result%x, [0.3_dp, 0.2_dp, 0.2_dp], 1.0e-14_dp, 'no-crossing position mismatch')
    call assert_allclose_1d(result%v, [0.1_dp, 0.0_dp, 0.0_dp], 0.0_dp, 'no-crossing velocity mismatch')
    call assert_true(.not. result%absorbed .and. .not. result%escaped_boundary, 'no-crossing terminal flags mismatch')
  end subroutine test_advance_no_crossing_fast_path

  subroutine test_advance_mesh_before_box_absorbs()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result

    call init_box_stepper(mesh, sim, field_solver, 0.8_dp)
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.5_dp, 0.2_dp, 0.2_dp], [1.0_dp, 0.0_dp, 0.0_dp], 0.0_dp, 1.0_dp, 1.0_dp, result, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(result%status == particle_step_ok, 'mesh-before-box status mismatch')
    call assert_true(result%absorbed .and. .not. result%escaped_boundary, 'mesh-before-box should absorb')
    call assert_true(result%elem_idx == 1_i32, 'mesh-before-box element mismatch')
    call assert_close_dp(result%x(1), 0.8_dp, 1.0e-12_dp, 'mesh-before-box hit position mismatch')
  end subroutine test_advance_mesh_before_box_absorbs

  subroutine test_advance_mesh_box_tie_absorbs()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result

    call init_box_stepper(mesh, sim, field_solver, 1.0_dp)
    sim%bc_high(1) = bc_open
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.5_dp, 0.2_dp, 0.2_dp], [1.0_dp, 0.0_dp, 0.0_dp], 0.0_dp, 1.0_dp, 0.8_dp, result, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(result%status == particle_step_ok, 'mesh/box tie status mismatch')
    call assert_true(result%absorbed .and. .not. result%escaped_boundary, 'mesh/box tie must prefer absorption')
    call assert_true(result%elem_idx == 1_i32, 'mesh/box tie element mismatch')
    call assert_allclose_1d(result%x, [1.0_dp, 0.2_dp, 0.2_dp], 1.0e-12_dp, 'mesh/box tie position mismatch')
  end subroutine test_advance_mesh_box_tie_absorbs

  subroutine test_advance_box_before_mesh_escapes()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result

    call init_box_stepper(mesh, sim, field_solver, 1.2_dp)
    sim%bc_high(1) = bc_open
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.5_dp, 0.2_dp, 0.2_dp], [1.0_dp, 0.0_dp, 0.0_dp], 0.0_dp, 1.0_dp, 1.0_dp, result, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(result%status == particle_step_ok, 'box-before-mesh status mismatch')
    call assert_true(.not. result%absorbed .and. result%escaped_boundary, 'box-before-mesh should escape')
    call assert_close_dp(result%x(1), 1.0_dp, 0.0_dp, 'open escape should stop at boundary event')
  end subroutine test_advance_box_before_mesh_escapes

  subroutine test_advance_reflected_remainder_absorbs()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result

    call init_box_stepper(mesh, sim, field_solver, 0.5_dp)
    sim%bc_high(1) = bc_reflect
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.8_dp, 0.2_dp, 0.2_dp], [1.0_dp, 0.0_dp, 0.0_dp], 0.0_dp, 1.0_dp, 1.0_dp, result, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(result%status == particle_step_ok, 'reflected remainder status mismatch')
    call assert_true(result%absorbed, 'reflected remainder should hit the mesh')
    call assert_close_dp(result%x(1), 0.5_dp, 1.0e-12_dp, 'reflected remainder hit position mismatch')
  end subroutine test_advance_reflected_remainder_absorbs

  subroutine test_advance_redistributed_reflect_is_counter_deterministic()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: first_result, repeated_result, different_result
    integer(i64), parameter :: first_counter(4) = [3_i64, 1_i64, 7_i64, 11_i64]
    integer(i64), parameter :: different_counter(4) = [3_i64, 1_i64, 8_i64, 11_i64]

    call init_box_stepper(mesh, sim, field_solver, 10.0_dp)
    sim%rng_seed = 24680_i32
    sim%bc_high(3) = bc_redistributed_reflect
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.2_dp, 0.3_dp, 0.8_dp], [0.0_dp, 0.0_dp, 0.4_dp], 0.0_dp, 1.0_dp, 1.0_dp, first_result, &
      boundary_rng_counter=first_counter, &
      cell=irradiation_cell_contract_type() &
      )
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.2_dp, 0.3_dp, 0.8_dp], [0.0_dp, 0.0_dp, 0.4_dp], 0.0_dp, 1.0_dp, 1.0_dp, repeated_result, &
      boundary_rng_counter=first_counter, &
      cell=irradiation_cell_contract_type() &
      )
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.2_dp, 0.3_dp, 0.8_dp], [0.0_dp, 0.0_dp, 0.4_dp], 0.0_dp, 1.0_dp, 1.0_dp, different_result, &
      boundary_rng_counter=different_counter, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(first_result%status == particle_step_ok, 'redistributed reflection status mismatch')
    call assert_allclose_1d( &
      first_result%x, repeated_result%x, 0.0_dp, &
      'same boundary RNG counter must reproduce the position exactly' &
      )
    call assert_true( &
      any(first_result%x(1:2) /= different_result%x(1:2)), &
      'different particle counters must produce different tangential positions' &
      )
    call assert_true( &
      all(first_result%x(1:2) > sim%box_min(1:2)) .and. all(first_result%x(1:2) < sim%box_max(1:2)), &
      'redistributed tangential position must stay strictly inside the face' &
      )
    call assert_allclose_1d( &
      first_result%v, [0.0_dp, 0.0_dp, -0.4_dp], 0.0_dp, &
      'redistributed reflection must preserve tangential velocity and reverse normal velocity' &
      )
  end subroutine test_advance_redistributed_reflect_is_counter_deterministic

  subroutine test_redistributed_reflect_face_statistics()
    integer(i32), parameter :: sample_count = 512_i32
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result
    integer(i32) :: sample
    integer(i64) :: counter(4)
    real(dp) :: sum_x, sum_y, sum_x2, sum_y2, sum_xy
    real(dp) :: mean_x, mean_y, variance_x, variance_y, correlation

    call init_box_stepper(mesh, sim, field_solver, 10.0_dp)
    sim%rng_seed = 24680_i32
    sim%bc_high(3) = bc_redistributed_reflect
    sum_x = 0.0_dp
    sum_y = 0.0_dp
    sum_x2 = 0.0_dp
    sum_y2 = 0.0_dp
    sum_xy = 0.0_dp
    do sample = 1_i32, sample_count
      counter = [3_i64, 1_i64, int(sample, i64), 11_i64]
      call advance_particle_step( &
        mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
        [0.2_dp, 0.3_dp, 0.8_dp], [0.0_dp, 0.0_dp, 0.4_dp], 0.0_dp, 1.0_dp, 1.0_dp, result, &
        boundary_rng_counter=counter, &
        cell=irradiation_cell_contract_type() &
        )
      call assert_true(result%status == particle_step_ok, 'redistributed sample status mismatch')
      sum_x = sum_x + result%x(1)
      sum_y = sum_y + result%x(2)
      sum_x2 = sum_x2 + result%x(1)*result%x(1)
      sum_y2 = sum_y2 + result%x(2)*result%x(2)
      sum_xy = sum_xy + result%x(1)*result%x(2)
    end do
    mean_x = sum_x/real(sample_count, dp)
    mean_y = sum_y/real(sample_count, dp)
    variance_x = sum_x2/real(sample_count, dp) - mean_x*mean_x
    variance_y = sum_y2/real(sample_count, dp) - mean_y*mean_y
    correlation = (sum_xy/real(sample_count, dp) - mean_x*mean_y)/sqrt(variance_x*variance_y)

    call assert_true(mean_x > 0.45_dp .and. mean_x < 0.55_dp, 'x sample mean must be near the face midpoint')
    call assert_true(mean_y > 0.45_dp .and. mean_y < 0.55_dp, 'y sample mean must be near the face midpoint')
    call assert_true( &
      variance_x > 0.06_dp .and. variance_x < 0.11_dp, &
      'x sample variance must be consistent with a uniform face coordinate' &
      )
    call assert_true( &
      variance_y > 0.06_dp .and. variance_y < 0.11_dp, &
      'y sample variance must be consistent with a uniform face coordinate' &
      )
    call assert_true(abs(correlation) < 0.15_dp, 'face-coordinate samples must not retain fixed axis correlation')
  end subroutine test_redistributed_reflect_face_statistics

  subroutine test_advance_periodic_remainder()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result

    call init_box_stepper(mesh, sim, field_solver, 10.0_dp)
    sim%bc_low(1) = bc_periodic
    sim%bc_high(1) = bc_periodic
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.8_dp, 0.2_dp, 0.2_dp], [1.0_dp, 0.0_dp, 0.0_dp], 0.0_dp, 1.0_dp, 1.0_dp, result, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(result%status == particle_step_ok, 'periodic remainder status mismatch')
    call assert_true(.not. result%absorbed .and. .not. result%escaped_boundary, 'periodic remainder should survive')
    call assert_close_dp(result%x(1), 0.8_dp, 1.0e-12_dp, 'periodic remainder position mismatch')
    call assert_close_dp(result%v(1), 1.0_dp, 0.0_dp, 'periodic remainder velocity mismatch')
  end subroutine test_advance_periodic_remainder

  subroutine test_advance_periodic_remainder_absorbs()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result

    call init_box_stepper(mesh, sim, field_solver, 0.5_dp)
    sim%bc_low(1) = bc_periodic
    sim%bc_high(1) = bc_periodic
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.8_dp, 0.2_dp, 0.2_dp], [1.0_dp, 0.0_dp, 0.0_dp], 0.0_dp, 1.0_dp, 1.0_dp, result, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(result%status == particle_step_ok, 'periodic remainder collision status mismatch')
    call assert_true(result%absorbed .and. .not. result%escaped_boundary, 'periodic remainder should hit the mesh')
    call assert_true(result%elem_idx == 1_i32, 'periodic remainder collision element mismatch')
    call assert_close_dp(result%x(1), 0.5_dp, 1.0e-12_dp, 'periodic remainder collision position mismatch')
  end subroutine test_advance_periodic_remainder_absorbs

  subroutine test_pure_b_periodic_preserves_energy()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result

    call init_box_stepper(mesh, sim, field_solver, 10.0_dp)
    sim%bc_low(1) = bc_periodic
    sim%bc_high(1) = bc_periodic
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 2.0_dp], &
      [0.75_dp, 0.75_dp, 0.2_dp], [1.0_dp, 0.0_dp, 0.0_dp], 1.0_dp, 1.0_dp, 1.0_dp, result, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(result%status == particle_step_ok, 'pure-B periodic step status mismatch')
    call assert_true(.not. result%escaped_boundary, 'pure-B periodic particle should survive')
    call assert_close_dp(sum(result%v*result%v), 1.0_dp, 2.0e-14_dp, 'pure-B periodic speed must be conserved')
  end subroutine test_pure_b_periodic_preserves_energy

  subroutine test_pure_b_reflect_preserves_energy()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result

    call init_box_stepper(mesh, sim, field_solver, 10.0_dp)
    sim%bc_high(1) = bc_reflect
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 2.0_dp], &
      [0.75_dp, 0.75_dp, 0.2_dp], [1.0_dp, 0.0_dp, 0.0_dp], 1.0_dp, 1.0_dp, 1.0_dp, result, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(result%status == particle_step_ok, 'pure-B reflection step status mismatch')
    call assert_true(.not. result%escaped_boundary, 'pure-B reflected particle should survive')
    call assert_close_dp(sum(result%v*result%v), 1.0_dp, 2.0e-14_dp, 'pure-B reflected speed must be conserved')
  end subroutine test_pure_b_reflect_preserves_energy

  subroutine test_strong_b_boundary_velocity_follows_outward_chord()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result

    call init_box_stepper(mesh, sim, field_solver, 10.0_dp)
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 4.0_dp], &
      [0.81_dp, 0.5_dp, 0.5_dp], [1.0_dp, 0.0_dp, 0.0_dp], 1.0_dp, 1.0_dp, 1.0_dp, result, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(result%status == particle_step_ok, 'strong-B boundary step status mismatch')
    call assert_true(result%escaped_boundary, 'strong-B chord crossing should escape through x-high')
    call assert_close_dp(result%x(1), sim%box_max(1), 0.0_dp, 'strong-B event must lie on x-high')
    call assert_true(result%v(1) > 0.0_dp, 'strong-B event velocity must point along the outward chord')
    call assert_close_dp(sum(result%v*result%v), 1.0_dp, 2.0e-14_dp, 'strong-B event speed must be conserved')
  end subroutine test_strong_b_boundary_velocity_follows_outward_chord

  subroutine test_constant_e_boundary_speed_matches_snapped_work()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result
    real(dp) :: x0(3), v0(3), expected_speed2

    call init_x_plane_mesh(mesh, 10.0_dp)
    sim = sim_config()
    sim%solver%method = 'direct'
    sim%solver%normalization = 'si'
    sim%use_box = .true.
    sim%box_min = [0.0_dp, 0.0_dp, 0.0_dp]
    sim%box_max = [0.3_dp, 1.0_dp, 1.0_dp]
    sim%e0 = [2.0_dp, 0.0_dp, 0.0_dp]
    call field_solver%init(mesh, sim)
    call field_solver%refresh(mesh)
    x0 = [0.1_dp, 0.5_dp, 0.5_dp]
    v0 = [1.0_dp, 0.0_dp, 0.0_dp]
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], x0, v0, 1.0_dp, 1.0_dp, 0.4_dp, result, &
      cell=irradiation_cell_contract_type() &
      )

    expected_speed2 = sum(v0*v0) + 2.0_dp*dot_product(sim%e0, result%x - x0)
    call assert_true(result%status == particle_step_ok, 'constant-E boundary step status mismatch')
    call assert_true(result%escaped_boundary, 'constant-E boundary crossing should escape')
    call assert_close_dp(result%x(1), sim%box_max(1), 0.0_dp, 'constant-E event position must be snapped to the face')
    call assert_close_dp( &
      sum(result%v*result%v), expected_speed2, 2.0e-14_dp, &
      'constant-E event speed must use discrete work to the snapped event position' &
      )
  end subroutine test_constant_e_boundary_speed_matches_snapped_work

  subroutine test_advance_corner_reflection()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result

    call init_box_stepper(mesh, sim, field_solver, 10.0_dp)
    sim%bc_high(1:2) = bc_reflect
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.8_dp, 0.8_dp, 0.2_dp], [1.0_dp, 1.0_dp, 0.0_dp], 0.0_dp, 1.0_dp, 1.0_dp, result, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(result%status == particle_step_ok, 'corner reflection status mismatch')
    call assert_allclose_1d(result%x, [0.2_dp, 0.2_dp, 0.2_dp], 1.0e-12_dp, 'corner reflection position mismatch')
    call assert_allclose_1d(result%v, [-1.0_dp, -1.0_dp, 0.0_dp], 0.0_dp, 'corner reflection velocity mismatch')
  end subroutine test_advance_corner_reflection

  subroutine test_advance_two_periodic_events()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result

    call init_box_stepper(mesh, sim, field_solver, 10.0_dp)
    sim%bc_low(1:2) = bc_periodic
    sim%bc_high(1:2) = bc_periodic
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.95_dp, 0.8_dp, 0.2_dp], [1.0_dp, 3.0_dp, 0.0_dp], 0.0_dp, 1.0_dp, 0.1_dp, result, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(result%status == particle_step_ok, 'two periodic events should complete')
    call assert_true(.not. result%absorbed .and. .not. result%escaped_boundary, 'periodic particle should survive')
    call assert_allclose_1d(result%x, [0.05_dp, 0.1_dp, 0.2_dp], 1.0e-12_dp, 'two-event position mismatch')
    call assert_allclose_1d(result%v, [1.0_dp, 3.0_dp, 0.0_dp], 0.0_dp, 'two-event velocity mismatch')
  end subroutine test_advance_two_periodic_events

  subroutine test_advance_three_reflect_events()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result
    real(dp) :: x0(3), v0(3)

    call init_box_stepper(mesh, sim, field_solver, 10.0_dp)
    sim%bc_low(1) = bc_reflect
    sim%bc_high(1) = bc_reflect
    x0 = [0.9_dp, 0.2_dp, 0.2_dp]
    v0 = [3.0_dp, 0.0_dp, 0.0_dp]
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], x0, v0, 0.0_dp, 1.0_dp, 1.0_dp, result, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(result%status == particle_step_ok, 'three box events should complete')
    call assert_allclose_1d(result%x, [0.1_dp, 0.2_dp, 0.2_dp], 1.0e-12_dp, 'three-event position mismatch')
    call assert_allclose_1d(result%v, [-3.0_dp, 0.0_dp, 0.0_dp], 0.0_dp, 'three-event velocity mismatch')
  end subroutine test_advance_three_reflect_events

  subroutine test_advance_eight_reflect_events()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result
    real(dp) :: x0(3), v0(3)

    call init_box_stepper(mesh, sim, field_solver, 10.0_dp)
    sim%bc_low(1) = bc_reflect
    sim%bc_high(1) = bc_reflect
    x0 = [0.9_dp, 0.2_dp, 0.2_dp]
    v0 = [8.0_dp, 0.0_dp, 0.0_dp]
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], x0, v0, 0.0_dp, 1.0_dp, 1.0_dp, result, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(result%status == particle_step_ok, 'eight box events should complete')
    call assert_allclose_1d(result%x, x0, 1.0e-12_dp, 'eight-event position mismatch')
    call assert_allclose_1d(result%v, v0, 0.0_dp, 'eight-event velocity mismatch')
  end subroutine test_advance_eight_reflect_events

  subroutine test_advance_nine_periodic_events_subdivides()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result
    real(dp) :: x0(3), v0(3)

    call init_box_stepper(mesh, sim, field_solver, 10.0_dp)
    sim%bc_low(1) = bc_periodic
    sim%bc_high(1) = bc_periodic
    x0 = [0.9_dp, 0.2_dp, 0.2_dp]
    v0 = [9.0_dp, 0.0_dp, 0.0_dp]
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], x0, v0, 0.0_dp, 1.0_dp, 1.0_dp, result, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(result%status == particle_step_ok, 'nine periodic events should complete by adaptive subdivision')
    call assert_allclose_1d(result%x, x0, 1.0e-11_dp, 'subdivided periodic position mismatch')
    call assert_allclose_1d(result%v, v0, 0.0_dp, 'subdivided periodic velocity mismatch')
    call assert_true(.not. result%absorbed .and. .not. result%escaped_boundary, 'periodic particle should survive')
  end subroutine test_advance_nine_periodic_events_subdivides

  !> With no y velocity, y records the latest barrier redistribution. Different returns within a
  !! step must not reuse it, including after periodic event overflow subdivides the remainder.
  subroutine test_periodic_subdivision_uses_distinct_barrier_return_draws()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(external_boundary_contract_type) :: contract
    type(particle_step_result) :: earlier, later, repeated
    real(dp) :: x0(3), v0(3), dt_earlier, dt_later, unsplit_u(3)
    integer(i32), parameter :: speeds(2) = [35_i32, 34_i32], earlier_returns(2) = [1_i32, 2_i32]
    integer(i32) :: scenario

    call init_box_stepper(mesh, sim, field_solver, 10.0_dp)
    sim%rng_seed = 12345
    sim%bc_low(1:2) = bc_periodic
    sim%bc_high(1:2) = bc_periodic
    sim%bc_low(3) = bc_reflect
    contract = external_boundary_contract_type()
    contract%barrier_override_high(3) = .true.
    contract%barrier_potential_high_v(3) = -1.0_dp
    contract%barrier_redistribute_high(3) = .true.
    x0 = [0.2_dp, 0.2_dp, 0.9_dp]

    do scenario = 1, 2
      v0 = [real(speeds(scenario), dp), 0.0_dp, 1.0_dp]
      dt_earlier = 0.10001_dp + 2.0_dp*real(earlier_returns(scenario) - 1, dp)
      dt_later = dt_earlier + 2.0_dp
      call advance_particle_step( &
        mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], x0, v0, -1.0_dp, 1.0_dp, dt_earlier, earlier, &
        boundary_contract=contract, boundary_rng_counter=[3_i64, 0_i64, 7_i64, 1_i64], &
        cell=irradiation_cell_contract_type() &
        )
      call advance_particle_step( &
        mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], x0, v0, -1.0_dp, 1.0_dp, dt_later, later, &
        boundary_contract=contract, boundary_rng_counter=[3_i64, 0_i64, 7_i64, 1_i64], &
        cell=irradiation_cell_contract_type() &
        )
      call assert_true(earlier%status == particle_step_ok .and. later%status == particle_step_ok, &
                       'subdivided barrier-return trajectory must complete')
      call assert_true(earlier%outer_barrier_return_count == earlier_returns(scenario), 'earlier return count')
      call assert_true(later%outer_barrier_return_count == earlier_returns(scenario) + 1, 'later return count')
      call assert_true(abs(later%x(2) - earlier%x(2)) > 1.0e-8_dp, 'distinct returns must not reuse the same draw')
      call assert_close_dp(sum(later%v*later%v), sum(v0*v0), 1.0e-10_dp, 'returns must conserve kinetic energy')
      if (scenario == 1) then
        call counter_uniforms(sim%rng_seed, [3_i64, 0_i64, 7_i64, 1_i64, 4_i64, 1009_i64], 1_i64, unsplit_u)
        call assert_close_dp(earlier%x(2), sim%box_min(2) + (sim%box_max(2) - sim%box_min(2))*unsplit_u(2), &
                             1.0e-12_dp, 'unsplit RNG sequence must be preserved')
      end if
      call advance_particle_step( &
        mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], x0, v0, -1.0_dp, 1.0_dp, dt_later, repeated, &
        boundary_contract=contract, boundary_rng_counter=[3_i64, 0_i64, 7_i64, 1_i64], &
        cell=irradiation_cell_contract_type() &
        )
      call assert_allclose_1d(repeated%x, later%x, 0.0_dp, 'subdivided return must be counter deterministic')
    end do
  end subroutine test_periodic_subdivision_uses_distinct_barrier_return_draws

  subroutine test_advance_ninth_box_event_fails()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result
    real(dp) :: x0(3), v0(3)

    call init_box_stepper(mesh, sim, field_solver, 10.0_dp)
    sim%bc_low(1) = bc_reflect
    sim%bc_high(1) = bc_reflect
    x0 = [0.9_dp, 0.2_dp, 0.2_dp]
    v0 = [9.0_dp, 0.0_dp, 0.0_dp]
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], x0, v0, 0.0_dp, 1.0_dp, 1.0_dp, result, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(result%status == particle_step_multiple_box_events, 'ninth box event must fail closed')
    call assert_allclose_1d(result%x, x0, 0.0_dp, 'failed step must preserve initial position')
    call assert_allclose_1d(result%v, v0, 0.0_dp, 'failed step must preserve initial velocity')
  end subroutine test_advance_ninth_box_event_fails

  subroutine test_upper_fourier_retry_completes_above_mesh()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result
    logical :: field_available

    call init_upper_retry_stepper(mesh, sim, field_solver, -1.0_dp)
    sim%bc_low(1) = bc_periodic
    sim%bc_high(1) = bc_periodic
    call advance_particle_step_upper_panel_fourier( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.25_dp, 0.5_dp, 0.5_dp], [2.0_dp, 0.0_dp, 0.0_dp], &
      0.0_dp, 1.0_dp, 1.0_dp, result, field_available, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(field_available, 'upper Fourier retry should remain available above the mesh')
    call assert_true(result%status == particle_step_ok, 'upper Fourier retry should complete periodic events')
    call assert_allclose_1d(result%x, [0.25_dp, 0.5_dp, 0.5_dp], 1.0e-12_dp, 'retry position mismatch')
    call assert_allclose_1d(result%v, [2.0_dp, 0.0_dp, 0.0_dp], 0.0_dp, 'retry velocity mismatch')
  end subroutine test_upper_fourier_retry_completes_above_mesh

  subroutine test_upper_fourier_retry_rejects_barrier_below_mesh_top()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result
    type(external_boundary_contract_type) :: contract
    real(dp) :: x0(3), v0(3)
    logical :: field_available

    call init_upper_retry_stepper(mesh, sim, field_solver, 0.4_dp)
    sim%bc_high(1) = bc_open
    contract%barrier_override_high(1) = .true.
    contract%barrier_potential_high_v(1) = 10.0_dp
    x0 = [0.9_dp, 0.5_dp, 0.3_dp]
    v0 = [2.0_dp, 0.0_dp, 1.0_dp]
    call advance_particle_step_upper_panel_fourier( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      x0, v0, 1.0_dp, 1.0_dp, 1.0_dp, result, field_available, boundary_contract=contract, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(.not. field_available, 'barrier potential at z<=H must make the retry unavailable')
    call assert_true(result%status == particle_step_invalid_boundary, 'unavailable barrier retry status mismatch')
    call assert_allclose_1d(result%x, x0, 0.0_dp, 'unavailable retry must preserve initial position')
    call assert_allclose_1d(result%v, v0, 0.0_dp, 'unavailable retry must preserve initial velocity')
  end subroutine test_upper_fourier_retry_rejects_barrier_below_mesh_top

  subroutine test_species_barrier_override_is_face_local()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(external_boundary_contract_type) :: contract
    type(particle_step_result) :: result

    call init_box_stepper(mesh, sim, field_solver, 10.0_dp)
    sim%phi_infty = -100.0_dp
    contract = external_boundary_contract_type()
    contract%barrier_override_high(3) = .true.
    contract%barrier_potential_high_v(3) = -1.0_dp

    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.2_dp, 0.2_dp, 0.9_dp], [0.0_dp, 0.0_dp, 1.0_dp], -1.0_dp, 1.0_dp, 0.2_dp, result, &
      boundary_contract=contract, &
      cell=irradiation_cell_contract_type() &
      )
    call assert_true(result%status == particle_step_ok, 'species barrier override status mismatch')
    call assert_true(.not. result%escaped_boundary, 'z-high override should return a sub-barrier electron')
    call assert_true(result%v(3) < 0.0_dp, 'returned electron must reverse its outward velocity')
    call assert_true(result%wall_outward_event_count == 1_i32, 'z-high outward event count mismatch')
    call assert_true(result%outer_barrier_return_count == 1_i32, 'outer barrier return count mismatch')
    call assert_true(result%outer_barrier_escape_count == 0_i32, 'outer barrier escape count mismatch')
    call assert_close_dp( &
      result%wall_outward_normal_kinetic_energy_j_sum, 0.5_dp, 1.0e-14_dp, &
      'z-high outward normal energy mismatch' &
      )

    contract%barrier_potential_high_v(3) = -0.1_dp
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.2_dp, 0.2_dp, 0.9_dp], [0.0_dp, 0.0_dp, 1.0_dp], -1.0_dp, 1.0_dp, 0.2_dp, result, &
      boundary_contract=contract, &
      cell=irradiation_cell_contract_type() &
      )
    call assert_true(result%escaped_boundary, 'z-high super-barrier electron should escape')
    call assert_true(result%outer_barrier_return_count == 0_i32, 'outer barrier return reset mismatch')
    call assert_true(result%outer_barrier_escape_count == 1_i32, 'outer barrier escape count mismatch')

    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.2_dp, 0.2_dp, 0.1_dp], [0.0_dp, 0.0_dp, -1.0_dp], -1.0_dp, 1.0_dp, 0.2_dp, result, &
      boundary_contract=contract, &
      cell=irradiation_cell_contract_type() &
      )
    call assert_true(result%escaped_boundary, 'z-low must remain ordinary escape when only z-high is overridden')
  end subroutine test_species_barrier_override_is_face_local

  subroutine test_species_barrier_return_is_cell_uniform()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(external_boundary_contract_type) :: contract
    type(particle_step_result) :: first, repeated, other

    call init_box_stepper(mesh, sim, field_solver, 10.0_dp)
    sim%bc_low(1:2) = bc_periodic
    sim%bc_high(1:2) = bc_periodic
    contract = external_boundary_contract_type()
    contract%barrier_override_high(3) = .true.
    contract%barrier_potential_high_v(3) = -1.0_dp
    contract%barrier_redistribute_high(3) = .true.

    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.2_dp, 0.2_dp, 0.9_dp], [0.3_dp, -0.4_dp, 1.0_dp], -1.0_dp, 1.0_dp, 0.2_dp, first, &
      boundary_contract=contract, &
      cell=irradiation_cell_contract_type() &
      )
    call assert_true( &
      first%status == particle_step_invalid_boundary, &
      'cell-uniform barrier return must require a unique counter' &
      )

    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.2_dp, 0.2_dp, 0.9_dp], [0.3_dp, -0.4_dp, 1.0_dp], -1.0_dp, 1.0_dp, 0.2_dp, first, &
      boundary_contract=contract, boundary_rng_counter=[3_i64, 0_i64, 7_i64, 1_i64], &
      cell=irradiation_cell_contract_type() &
      )
    call assert_true(first%status == particle_step_ok, 'cell-uniform barrier return status mismatch')
    call assert_true(.not. first%escaped_boundary, 'sub-barrier electron must return')
    call assert_true(first%outer_barrier_return_count == 1_i32, 'cell-uniform return count mismatch')
    call assert_close_dp(first%v(1), 0.3_dp, 0.0_dp, 'returned tangential x velocity must be preserved')
    call assert_close_dp(first%v(2), -0.4_dp, 0.0_dp, 'returned tangential y velocity must be preserved')
    call assert_close_dp(first%v(3), -1.0_dp, 0.0_dp, 'returned normal velocity must reverse')
    call assert_true( &
      all(first%x(1:2) > sim%box_min(1:2)) .and. all(first%x(1:2) < sim%box_max(1:2)) .and. &
      first%x(3) < sim%box_max(3), 'returned particle must stay inside the cell' &
      )

    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.2_dp, 0.2_dp, 0.9_dp], [0.3_dp, -0.4_dp, 1.0_dp], -1.0_dp, 1.0_dp, 0.2_dp, repeated, &
      boundary_contract=contract, boundary_rng_counter=[3_i64, 0_i64, 7_i64, 1_i64], &
      cell=irradiation_cell_contract_type() &
      )
    call assert_allclose_1d(repeated%x, first%x, 0.0_dp, 'same counter must give the same return position')
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.2_dp, 0.2_dp, 0.9_dp], [0.3_dp, -0.4_dp, 1.0_dp], -1.0_dp, 1.0_dp, 0.2_dp, other, &
      boundary_contract=contract, boundary_rng_counter=[3_i64, 0_i64, 8_i64, 1_i64], &
      cell=irradiation_cell_contract_type() &
      )
    call assert_true( &
      any(abs(other%x(1:2) - first%x(1:2)) > 1.0e-6_dp), &
      'different particles must not return to the same in-plane position' &
      )
    call assert_close_dp(other%x(3), first%x(3), 1.0e-14_dp, 'return height must not depend on the counter')
  end subroutine test_species_barrier_return_is_cell_uniform

  !> 面内に電位差があるH面で、別位置へ戻す粒子の全エネルギーを保ち、届かない遅い粒子は横切り位置へ戻す。
  subroutine test_species_barrier_cell_uniform_return_conserves_energy()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(external_boundary_contract_type) :: contract
    type(particle_step_result) :: result
    real(dp) :: x0(3), v0(3), phi_start, phi_end

    call init_x_plane_mesh(mesh, 10.0_dp)
    sim = sim_config()
    sim%solver%method = 'direct'
    sim%solver%normalization = 'si'
    sim%use_box = .true.
    sim%box_min = [0.0_dp, 0.0_dp, 0.0_dp]
    sim%box_max = [1.0_dp, 1.0_dp, 1.0_dp]
    ! phi = 2x on z-high: an electron returning at larger x gains 2*(x_return - x_crossing) of kinetic energy.
    sim%e0 = [-2.0_dp, 0.0_dp, 0.0_dp]
    sim%bc_low(1:2) = bc_periodic
    sim%bc_high(1:2) = bc_periodic
    call field_solver%init(mesh, sim)
    call field_solver%refresh(mesh)
    contract = external_boundary_contract_type()
    contract%barrier_override_high(3) = .true.
    contract%barrier_potential_high_v(3) = -10.0_dp
    contract%barrier_redistribute_high(3) = .true.

    x0 = [0.5_dp, 0.2_dp, 0.95_dp]
    v0 = [0.0_dp, 0.0_dp, 3.0_dp]
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], x0, v0, -1.0_dp, 1.0_dp, 0.1_dp, result, &
      boundary_contract=contract, boundary_rng_counter=[3_i64, 0_i64, 7_i64, 1_i64], &
      cell=irradiation_cell_contract_type() &
      )
    call assert_true(result%status == particle_step_ok, 'energetic barrier return status mismatch')
    call assert_true(result%outer_barrier_return_count == 1_i32, 'energetic electron must return from the barrier')
    call assert_true(abs(result%x(2) - x0(2)) > 1.0e-3_dp, 'energetic return must be redistributed in the plane')
    call eval_snapshot_local_phi(field_solver, mesh, sim, x0, phi_start)
    call eval_snapshot_local_phi(field_solver, mesh, sim, result%x, phi_end)
    call assert_close_dp( &
      0.5_dp*sum(result%v*result%v) - phi_end, 0.5_dp*sum(v0*v0) - phi_start, 1.0e-10_dp, &
      'redistributed barrier return must conserve total energy' &
      )

    ! 0.005 J of normal energy cannot climb the 2*(x_crossing - x_return) step to most return positions.
    x0 = [0.9_dp, 0.2_dp, 0.99_dp]
    v0 = [0.0_dp, 0.0_dp, 0.1_dp]
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], x0, v0, -1.0_dp, 1.0_dp, 0.2_dp, result, &
      boundary_contract=contract, boundary_rng_counter=[3_i64, 0_i64, 7_i64, 1_i64], &
      cell=irradiation_cell_contract_type() &
      )
    call assert_true(result%status == particle_step_ok, 'slow barrier return status mismatch')
    call assert_true(result%outer_barrier_return_count == 1_i32, 'slow electron must return from the barrier')
    call assert_close_dp(result%x(2), x0(2), 1.0e-12_dp, 'unreachable return position must fall back to the crossing')
    call eval_snapshot_local_phi(field_solver, mesh, sim, x0, phi_start)
    call eval_snapshot_local_phi(field_solver, mesh, sim, result%x, phi_end)
    call assert_close_dp( &
      0.5_dp*sum(result%v*result%v) - phi_end, 0.5_dp*sum(v0*v0) - phi_start, 1.0e-10_dp, &
      'crossing-point barrier return must conserve total energy' &
      )
  end subroutine test_species_barrier_cell_uniform_return_conserves_energy

  subroutine test_species_barrier_corner_ordinary_open_escapes()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(external_boundary_contract_type) :: contract
    type(particle_step_result) :: result

    call init_box_stepper(mesh, sim, field_solver, 10.0_dp)
    sim%bc_high(2) = bc_redistributed_reflect
    contract = external_boundary_contract_type()
    contract%barrier_override_high(3) = .true.
    contract%barrier_potential_high_v(3) = -10.0_dp
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.9_dp, 0.9_dp, 0.9_dp], [1.0_dp, 1.0_dp, 1.0_dp], -1.0_dp, 1.0_dp, 0.2_dp, result, &
      boundary_contract=contract, &
      cell=irradiation_cell_contract_type() &
      )

    call assert_true(result%status == particle_step_ok, 'ordinary-open barrier corner status mismatch')
    call assert_true(result%escaped_boundary, 'an ordinary-open face must make the corner terminal')
  end subroutine test_species_barrier_corner_ordinary_open_escapes

  subroutine test_species_barrier_corner_redistribution_with_counter()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(external_boundary_contract_type) :: contract
    type(particle_step_result) :: result

    call init_box_stepper(mesh, sim, field_solver, 10.0_dp)
    sim%bc_high(1) = bc_redistributed_reflect
    contract = external_boundary_contract_type()
    contract%barrier_override_high(3) = .true.
    contract%barrier_potential_high_v(3) = -10.0_dp
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.9_dp, 0.2_dp, 0.9_dp], [1.0_dp, 0.0_dp, 1.0_dp], -1.0_dp, 1.0_dp, 0.2_dp, result, &
      boundary_contract=contract, boundary_rng_counter=[1_i64, 0_i64, 1_i64, 1_i64], &
      cell=irradiation_cell_contract_type() &
      )
    call assert_true(result%status == particle_step_ok, 'counter-backed barrier redistribution status mismatch')
    call assert_true(.not. result%escaped_boundary, 'counter-backed barrier return should survive')
  end subroutine test_species_barrier_corner_redistribution_with_counter

  subroutine test_advance_invalid_boundary_status_namespace()
    type(mesh_type) :: mesh
    type(sim_config) :: sim
    type(electrostatic_snapshot_type) :: field_solver
    type(particle_step_result) :: result

    call init_box_stepper(mesh, sim, field_solver, 10.0_dp)
    sim%bc_high(1) = -1_i32
    call advance_particle_step( &
      mesh, sim, field_solver, [0.0_dp, 0.0_dp, 0.0_dp], &
      [0.8_dp, 0.2_dp, 0.2_dp], [1.0_dp, 0.0_dp, 0.0_dp], 0.0_dp, 1.0_dp, 1.0_dp, result, &
      cell=irradiation_cell_contract_type() &
      )
    call assert_true( &
      result%status == particle_step_invalid_boundary, &
      'invalid boundary-action status must map into the particle-step namespace' &
      )
  end subroutine test_advance_invalid_boundary_status_namespace

end program test_particle_stepper
