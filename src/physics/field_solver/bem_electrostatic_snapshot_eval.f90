!> `bem_electrostatic_snapshot` の局所電場・電位評価を実装する submodule。
submodule(bem_electrostatic_snapshot) bem_electrostatic_snapshot_eval
  use bem_coulomb_fmm_periodic_nonzero_upper_vacuum, only: &
    upper_vacuum_eval_ok
  use bem_finite, only: all_finite
  implicit none
contains

  module procedure eval_snapshot_local_e
  real(dp) :: zero_potential, zero_field
  integer(i32) :: status

  if (self%diagnostics%upper_fourier_switch_active .and. &
      position(3) >= self%diagnostics%upper_fourier_switch_height_m) then
    call eval_periodic_nonzero_upper_vacuum( &
      self%upper_fourier_plan, mesh%q_elem, position, zero_potential, electric_field, status, use_cache=.true. &
      )
    if (status /= 0_i32) error stop 'upper Fourier switch evaluated a target below the source panels.'
    if (self%use_zero_mode) then
      call eval_periodic_zero_mode_field(self%zero_plan, self%zero_state, position(3), zero_mode_trace_plus, zero_field)
      electric_field(3) = electric_field(3) + zero_field
    end if
  else if (self%use_cached_kneq0) then
    if (self%cached_k0_fast_ready) then
      call eval_e_field_solver(self%nonzero_solver, mesh, position, electric_field, skip_k0=.true., leaf_hint=leaf_hint)
      electric_field(3) = electric_field(3) + self%cached_k0_ez_offset
    else
      call eval_e_field_solver(self%nonzero_solver, mesh, position, electric_field, leaf_hint=leaf_hint)
      if (self%use_zero_mode) then
        call eval_periodic_zero_mode_field(self%zero_plan, self%zero_state, position(3), zero_mode_trace_plus, zero_field)
        electric_field(3) = electric_field(3) + zero_field
      end if
    end if
  else if (self%use_panel_spectral_reference) then
    call eval_periodic_nonzero_panel_reference( &
      mesh, position, self%periodic_length(1), self%periodic_length(2), &
      self%periodic_options%reference_mode_layers, self%periodic_options%panel_quadrature_order, &
      zero_potential, electric_field &
      )
    if (self%use_zero_mode) then
      call eval_periodic_zero_mode_field(self%zero_plan, self%zero_state, position(3), zero_mode_trace_plus, zero_field)
      electric_field(3) = electric_field(3) + zero_field
    end if
  else
    call eval_e_field_solver(self%nonzero_solver, mesh, position, electric_field, leaf_hint=leaf_hint)
    if (self%use_zero_mode) then
      call eval_periodic_zero_mode_field(self%zero_plan, self%zero_state, position(3), zero_mode_trace_plus, zero_field)
      electric_field(3) = electric_field(3) + zero_field
    end if
  end if
  electric_field = electric_field + self%prescribed_e
  end procedure eval_snapshot_local_e

  !> 上部真空域のfactorized P0-panel k/=0場へ、通常snapshotと同じk=0・一様場を合成する。
  module procedure eval_snapshot_upper_panel_fourier_e
  real(dp) :: potential, zero_potential, zero_field
  integer(i32) :: status

  electric_field = 0.0_dp
  available = self%use_upper_panel_fourier_retry
  if (.not. available) return
  ! The retry backend may be built without a snapshot refresh (tests); fall back to the panel loop then.
  call eval_periodic_nonzero_upper_vacuum(self%upper_fourier_plan, mesh%q_elem, position, potential, electric_field, status, &
                                          use_cache=self%upper_fourier_plan%cached)
  available = status == upper_vacuum_eval_ok
  if (.not. available) then
    electric_field = 0.0_dp
    return
  end if
  if (self%use_zero_mode) then
    call eval_periodic_zero_mode( &
      self%zero_plan, self%zero_state, position(3), zero_mode_trace_plus, zero_potential, zero_field &
      )
    electric_field(3) = electric_field(3) + zero_field
  end if
  electric_field = electric_field + self%prescribed_e
  end procedure eval_snapshot_upper_panel_fourier_e

  !> 上部真空域のfactorized P0-panel場から、barrier判定と整合する電位を返す。
  module procedure eval_snapshot_upper_panel_fourier_phi
  real(dp) :: electric_field_dummy(3), zero_potential, zero_field
  integer(i32) :: status

  potential = 0.0_dp
  available = self%use_upper_panel_fourier_retry
  if (.not. available) return
  call eval_periodic_nonzero_upper_vacuum(self%upper_fourier_plan, mesh%q_elem, position, potential, electric_field_dummy, status, &
                                          use_cache=self%upper_fourier_plan%cached)
  available = status == upper_vacuum_eval_ok
  if (.not. available) then
    potential = 0.0_dp
    return
  end if
  if (self%use_zero_mode) then
    call eval_periodic_zero_mode( &
      self%zero_plan, self%zero_state, position(3), zero_mode_trace_plus, zero_potential, zero_field &
      )
    potential = potential + zero_potential
  end if
  potential = potential - dot_product(self%prescribed_e, position)
  end procedure eval_snapshot_upper_panel_fourier_phi

  module procedure eval_snapshot_local_phi
  real(dp) :: zero_potential, electric_field_dummy(3)
  integer(i32) :: status

  if (self%diagnostics%upper_fourier_switch_active .and. &
      position(3) >= self%diagnostics%upper_fourier_switch_height_m) then
    call eval_periodic_nonzero_upper_vacuum( &
      self%upper_fourier_plan, mesh%q_elem, position, potential, electric_field_dummy, status, use_cache=.true. &
      )
    if (status /= 0_i32) error stop 'upper Fourier switch evaluated a target below the source panels.'
    if (self%use_zero_mode) then
      call eval_periodic_zero_mode_potential(self%zero_plan, self%zero_state, position(3), zero_potential)
      potential = potential + zero_potential
    end if
  else if (self%use_cached_kneq0) then
    if (self%cached_k0_fast_ready) then
      call eval_potential_field_solver(self%nonzero_solver, mesh, sim, position, potential, skip_k0=.true., leaf_hint=leaf_hint)
      potential = potential + self%cached_k0_phi_z0 - self%cached_k0_ez_offset*(position(3) - self%cached_k0_z0)
    else
      call eval_potential_field_solver(self%nonzero_solver, mesh, sim, position, potential, leaf_hint=leaf_hint)
      if (self%use_zero_mode) then
        call eval_periodic_zero_mode_potential(self%zero_plan, self%zero_state, position(3), zero_potential)
        potential = potential + zero_potential
      end if
    end if
  else if (self%use_panel_spectral_reference) then
    call eval_periodic_nonzero_panel_reference( &
      mesh, position, self%periodic_length(1), self%periodic_length(2), &
      self%periodic_options%reference_mode_layers, self%periodic_options%panel_quadrature_order, &
      potential, electric_field_dummy &
      )
    if (self%use_zero_mode) then
      call eval_periodic_zero_mode_potential(self%zero_plan, self%zero_state, position(3), zero_potential)
      potential = potential + zero_potential
    end if
  else
    call eval_potential_field_solver(self%nonzero_solver, mesh, sim, position, potential, leaf_hint=leaf_hint)
    if (self%use_zero_mode) then
      call eval_periodic_zero_mode_potential(self%zero_plan, self%zero_state, position(3), zero_potential)
      potential = potential + zero_potential
    end if
  end if
  potential = potential - dot_product(self%prescribed_e, position)
  end procedure eval_snapshot_local_phi

  module procedure eval_snapshot_local_phi_without_primary_self
  type(panel_geometry_type) :: geometry
  real(dp) :: self_potential, self_field(3)
  integer(i32) :: geometry_status

  if (element < 1_i32 .or. element > mesh%nelem) then
    error stop 'snapshot self exclusion element index is out of range.'
  end if

  call eval_snapshot_local_phi(self, mesh, sim, mesh%centers(:, element), potential)
  call init_panel_geometry( &
    mesh%v0(:, element), mesh%v1(:, element), mesh%v2(:, element), geometry, geometry_status &
    )
  if (geometry_status /= panel_geometry_ok) then
    error stop 'snapshot self exclusion received invalid panel geometry.'
  end if
  call panel_potential_field( &
    geometry, mesh%q_elem(element), mesh%centers(:, element), panel_side_principal_value, &
    self_potential, self_field &
    )
  potential = potential - self_potential
  end procedure eval_snapshot_local_phi_without_primary_self

  module procedure compute_snapshot_mesh_potential
  integer(i32) :: element, leaf_hint, first_element, last_element

  if (size(potential) /= mesh%nelem) error stop 'snapshot mesh-potential size mismatch.'
  first_element = 1_i32
  last_element = mesh%nelem
  if (present(first)) first_element = first
  if (present(last)) last_element = last
  potential = 0.0_dp
  if (self%use_panel_spectral_reference .or. self%use_cached_kneq0) then
    ! 点ごとの評価は state を読むだけなので、粒子ループの電場評価と同じく thread で分けられる。
    !$omp parallel default(none) shared(self, mesh, sim, potential, first_element, last_element) &
    !$omp   private(element, leaf_hint)
    leaf_hint = 0_i32
    !$omp do schedule(dynamic, 64)
    do element = first_element, last_element
      call eval_snapshot_local_phi(self, mesh, sim, mesh%centers(:, element), potential(element), leaf_hint=leaf_hint)
    end do
    !$omp end do
    !$omp end parallel
  else
    call self%nonzero_solver%compute_mesh_potential(mesh, sim, potential, first_element, last_element)
    do element = first_element, last_element
      potential(element) = potential(element) - &
                           dot_product(self%prescribed_e, mesh%centers(:, element))
    end do
  end if
  end procedure compute_snapshot_mesh_potential

  !> 候補電荷差分へ cached k/=0 演算子を作用させ、局所電位ステップを測る。
  module procedure measure_snapshot_kneq0_potential_step
  real(dp), allocatable :: charge_step(:), potential_step(:)

  if (.not. self%use_cached_kneq0 .or. self%use_panel_spectral_reference) then
    error stop 'kneq0 potential-step measurement is available only for cached_kneq0 snapshots.'
  end if
  if (size(candidate_charge) /= mesh%nelem) then
    error stop 'kneq0 potential-step measurement requires one candidate charge per mesh element.'
  end if
  if (present(delta_phi_v)) then
    if (size(delta_phi_v) /= mesh%nelem) then
      error stop 'kneq0 potential-step output size mismatch.'
    end if
  end if
  if (.not. all_finite(candidate_charge) .or. .not. all_finite(mesh%q_elem)) then
    error stop 'kneq0 potential-step measurement requires finite charges.'
  end if

  max_abs_delta_phi_v = 0.0_dp
  if (present(delta_phi_v)) delta_phi_v = 0.0_dp
  if (mesh%nelem <= 0_i32) return

  allocate (charge_step(mesh%nelem), potential_step(mesh%nelem))
  charge_step = candidate_charge - mesh%q_elem
  if (.not. all_finite(charge_step)) then
    error stop 'kneq0 potential-step charge difference is not finite.'
  end if
  call self%nonzero_solver%compute_cached_kneq0_mesh_potential_step( &
    mesh, charge_step, potential_step &
    )
  max_abs_delta_phi_v = maxval(abs(potential_step))
  if (present(delta_phi_v)) delta_phi_v = potential_step
  end procedure measure_snapshot_kneq0_potential_step

end submodule bem_electrostatic_snapshot_eval
