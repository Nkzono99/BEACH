!> Public field-solver adapter contract for triangle-P0 panel FMM.
program test_dynamics_panel_fmm
  use bem_kinds, only: dp, i32
  use bem_types, only: mesh_type, sim_config
  use bem_templates, only: make_plane
  use bem_field_solver, only: field_solver_type, &
                              eval_e_field_solver, eval_potential_field_solver
  use bem_physics_config_types, only: periodic2_physics_config
  use bem_panel_surface_sides, only: resolve_panel_surface_sides, panel_surface_side_ok
  use test_support, only: test_init, test_begin, test_end, test_summary, assert_true, assert_equal_i32
  implicit none

  type(mesh_type) :: mesh
  type(field_solver_type) :: direct_solver, fmm_solver
  type(sim_config) :: direct_sim, fmm_sim
  type(periodic2_physics_config) :: periodic
  real(dp), parameter :: fmm_relative_tolerance = 2.0e-3_dp
  real(dp) :: target(3), direct_e(3), fmm_e(3), direct_phi, fmm_phi, rel_e, rel_phi
  real(dp), allocatable :: direct_mesh_phi(:), fmm_mesh_phi(:)
  integer(i32) :: element, status
  character(len=128) :: message

  call test_init(3)

  ! FMM-vs-direct panel accuracy over expansion orders is test_coulomb_fmm_core_panel's contract. This file
  ! checks only the field-solver adapter: option wiring, refresh, the single self term, and kernel auto resolution.
  call test_begin('panel_fmm_adapter_matches_direct_and_refreshes_charge')
  call make_plane(mesh, size_x=1.6_dp, size_y=1.6_dp, nx=4_i32, ny=4_i32, center=[0.0_dp, 0.0_dp, 0.0_dp])
  do element = 1_i32, mesh%nelem
    mesh%q_elem(element) = 1.0e-12_dp*(1.0_dp + 0.2_dp*sin(real(element, dp)))
  end do
  call resolve_panel_surface_sides(mesh, 'normal_plus', status, message)
  call assert_equal_i32(status, panel_surface_side_ok, 'panel side setup status')

  direct_sim = sim_config()
  direct_sim%solver%method = 'direct'
  direct_sim%field_bc_mode = 'free'
  call direct_solver%init(mesh, direct_sim)

  fmm_sim = direct_sim
  fmm_sim%solver%method = 'fmm'
  fmm_sim%use_box = .true.
  fmm_sim%box_min = [-1.2_dp, -1.2_dp, -0.5_dp]
  fmm_sim%box_max = [1.2_dp, 1.2_dp, 2.5_dp]
  fmm_sim%solver%tree_theta = 0.45_dp
  fmm_sim%solver%tree_leaf_max = 4_i32
  fmm_sim%solver%has_tree_theta = .true.
  fmm_sim%solver%has_tree_leaf_max = .true.
  call fmm_solver%init(mesh, fmm_sim)

  target = [0.17_dp, -0.21_dp, 0.42_dp]
  call eval_e_field_solver(direct_solver, mesh, target, direct_e)
  call eval_e_field_solver(fmm_solver, mesh, target, fmm_e)
  call eval_potential_field_solver(direct_solver, mesh, direct_sim, target, direct_phi)
  call eval_potential_field_solver(fmm_solver, mesh, fmm_sim, target, fmm_phi)
  rel_e = sqrt(sum((fmm_e - direct_e)**2))/max(sqrt(sum(direct_e*direct_e)), tiny(1.0_dp))
  rel_phi = abs(fmm_phi - direct_phi)/max(abs(direct_phi), tiny(1.0_dp))
  call assert_true(rel_e < fmm_relative_tolerance, 'panel FMM adapter field error exceeds tolerance')
  call assert_true(rel_phi < fmm_relative_tolerance, 'panel FMM adapter potential error exceeds tolerance')
  allocate (direct_mesh_phi(mesh%nelem), fmm_mesh_phi(mesh%nelem))
  call direct_solver%compute_mesh_potential(mesh, direct_sim, direct_mesh_phi)
  call fmm_solver%compute_mesh_potential(mesh, fmm_sim, fmm_mesh_phi)
  call assert_true( &
    maxval(abs(fmm_mesh_phi - direct_mesh_phi))/max(maxval(abs(direct_mesh_phi)), tiny(1.0_dp)) < &
    fmm_relative_tolerance, &
    'panel FMM mesh potential must not add a second self term' &
    )
  call fmm_solver%compute_mesh_potential(mesh, fmm_sim, direct_mesh_phi, first=2_i32, last=mesh%nelem - 1_i32)
  call assert_true( &
    all(direct_mesh_phi(2:mesh%nelem - 1) == fmm_mesh_phi(2:mesh%nelem - 1)) .and. &
    direct_mesh_phi(1) == 0.0_dp .and. direct_mesh_phi(mesh%nelem) == 0.0_dp, &
    'panel FMM mesh potential of a range must be the values of the whole mesh' &
    )
  call fmm_solver%compute_mesh_potential(mesh, fmm_sim, direct_mesh_phi, first=mesh%nelem + 1_i32, last=mesh%nelem)
  call assert_true(all(direct_mesh_phi == 0.0_dp), 'panel FMM mesh potential of no element must be zero')
  deallocate (direct_mesh_phi, fmm_mesh_phi)

  do element = 1_i32, mesh%nelem
    mesh%q_elem(element) = 1.0e-12_dp*(0.6_dp + 0.3_dp*cos(0.5_dp*real(element, dp)))
  end do
  call fmm_solver%refresh(mesh)
  call eval_e_field_solver(direct_solver, mesh, target, direct_e)
  call eval_e_field_solver(fmm_solver, mesh, target, fmm_e)
  call eval_potential_field_solver(direct_solver, mesh, direct_sim, target, direct_phi)
  call eval_potential_field_solver(fmm_solver, mesh, fmm_sim, target, fmm_phi)
  rel_e = sqrt(sum((fmm_e - direct_e)**2))/max(sqrt(sum(direct_e*direct_e)), tiny(1.0_dp))
  rel_phi = abs(fmm_phi - direct_phi)/max(abs(direct_phi), tiny(1.0_dp))
  call assert_true(rel_e < fmm_relative_tolerance, 'refreshed panel FMM field error exceeds tolerance')
  call assert_true(rel_phi < fmm_relative_tolerance, 'refreshed panel FMM potential error exceeds tolerance')
  call test_end()

  call test_begin('panel_auto_selects_fmm_adapter')
  fmm_sim = direct_sim
  fmm_sim%solver%method = 'auto'
  fmm_sim%solver%tree_min_nelem = mesh%nelem
  call fmm_solver%init(mesh, fmm_sim)
  call assert_true(trim(fmm_solver%mode) == 'fmm', 'panel auto case at tree_min_nelem must select FMM')
  call eval_e_field_solver(direct_solver, mesh, target, direct_e)
  call eval_e_field_solver(fmm_solver, mesh, target, fmm_e)
  rel_e = sqrt(sum((fmm_e - direct_e)**2))/max(sqrt(sum(direct_e*direct_e)), tiny(1.0_dp))
  call assert_true(rel_e < fmm_relative_tolerance, 'auto panel kernel must evaluate the FMM panel field')
  call test_end()
  call test_solver_reinitialization()
  call test_summary()

contains

  subroutine test_solver_reinitialization()
    type(mesh_type) :: small_mesh, empty_mesh
    type(field_solver_type) :: solver, reference
    type(sim_config) :: sim, reference_sim
    character(len=8), parameter :: modes(5) = [character(len=8) :: 'fmm', 'fmm', 'treecode', 'direct', 'fmm']
    real(dp) :: r(3), actual_e(3), actual_phi
    integer :: iteration

    call test_begin('panel_solver_reinitialization_and_empty_refresh_preserve_fields')
    reference_sim%solver%method = 'direct'
    r = [0.13_dp, -0.17_dp, 0.4_dp]
    do iteration = 1, size(modes)
      call make_plane(small_mesh, size_x=1.0_dp, size_y=1.0_dp, &
                      nx=int(iteration, i32), ny=1_i32, center=[0.0_dp, 0.0_dp, 0.0_dp])
      small_mesh%q_elem = 1.0e-12_dp
      call resolve_panel_surface_sides(small_mesh, 'normal_plus', status, message)
      call assert_equal_i32(status, panel_surface_side_ok, 'reinitialization panel sides')
      sim = reference_sim
      sim%solver%method = modes(iteration)
      sim%solver%has_tree_leaf_max = .true.
      sim%solver%tree_leaf_max = 32_i32
      sim%solver%normalization = 'length'
      sim%solver%length_scale = 2.0_dp
      call reference%init(small_mesh, reference_sim)
      call solver%init(small_mesh, sim)
      call check_fields(solver, reference, small_mesh, sim, reference_sim, r)
      if (trim(sim%solver%method) == 'fmm') then
        call solver%refresh(empty_mesh)
        call eval_e_field_solver(solver, empty_mesh, r, actual_e)
        call eval_potential_field_solver(solver, empty_mesh, sim, r, actual_phi)
        call assert_true(all(actual_e == 0.0_dp), 'empty mesh must have zero field')
        call assert_true(actual_phi == 0.0_dp, 'empty mesh must have zero potential')
        call solver%refresh(small_mesh)
        call check_fields(solver, reference, small_mesh, sim, reference_sim, r)
        ! A different source count must rebuild the plan without reinitializing options.
        call make_plane(small_mesh, size_x=1.0_dp, size_y=1.0_dp, &
                        nx=2_i32*int(iteration, i32), ny=1_i32, center=[0.0_dp, 0.0_dp, 0.0_dp])
        small_mesh%q_elem = -2.0e-12_dp
        call resolve_panel_surface_sides(small_mesh, 'normal_plus', status, message)
        call assert_equal_i32(status, panel_surface_side_ok, 'resized panel sides')
        call reference%init(small_mesh, reference_sim)
        call solver%refresh(small_mesh)
        call check_fields(solver, reference, small_mesh, sim, reference_sim, r)
      end if
    end do
    ! Reinitializing to direct also releases the last FMM state.
    call solver%init(small_mesh, reference_sim)
    call test_end()
  end subroutine test_solver_reinitialization

  subroutine check_fields(solver, reference, current_mesh, sim, reference_sim, r)
    type(field_solver_type), intent(inout) :: solver, reference
    type(mesh_type), intent(in) :: current_mesh
    type(sim_config), intent(in) :: sim, reference_sim
    real(dp), intent(in) :: r(3)
    real(dp) :: actual_e(3), expected_e(3), actual_phi, expected_phi

    call eval_e_field_solver(solver, current_mesh, r, actual_e)
    call eval_e_field_solver(reference, current_mesh, r, expected_e)
    call eval_potential_field_solver(solver, current_mesh, sim, r, actual_phi)
    call eval_potential_field_solver(reference, current_mesh, reference_sim, r, expected_phi)
    call assert_true(maxval(abs(actual_e - expected_e)) < 1.0e-10_dp*maxval(abs(expected_e)), &
                     'reused solver field must match direct panel integration')
    call assert_true(abs(actual_phi - expected_phi) < 1.0e-10_dp*abs(expected_phi), &
                     'reused solver potential must match direct panel integration')
  end subroutine check_fields

end program test_dynamics_panel_fmm
