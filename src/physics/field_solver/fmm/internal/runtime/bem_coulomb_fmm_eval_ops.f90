!> Coulomb FMM 電場評価。
module bem_coulomb_fmm_eval_ops
  use bem_kinds, only: dp, i32
  use bem_constants, only: k_coulomb
  use bem_panel_kernel, only: panel_potential_field_translated, panel_field_sum_soa_dp, &
                              panel_potential_sum_soa_dp, panel_field_sum_soa_sp, &
                              panel_potential_sum_soa_sp, point_field_sum_soa_sp, point_potential_sum_soa_sp
  use bem_coulomb_fmm_types, only: fmm_plan_type, fmm_state_type, fmm_tree_type
  use bem_coulomb_fmm_basis, only: build_axis_powers
  use bem_coulomb_fmm_periodic, only: wrap_periodic2_point, use_periodic2_cached_kneq0
  use bem_coulomb_fmm_tree_utils, only: octant_index
  use bem_periodic_zero_mode_eval, only: eval_periodic_zero_mode_field, eval_periodic_zero_mode_potential, zero_mode_trace_plus
  use bem_periodic_shell_mean, only: eval_periodic_shell_mean_slope, eval_periodic_shell_mean_value
  implicit none
  private

  public :: core_eval_points_impl
  public :: core_eval_direct_points_impl
  public :: core_eval_point_impl
  public :: core_eval_potential_points_impl
  public :: core_eval_direct_potential_points_impl
  public :: core_eval_potential_point_impl

contains

  !> 複数の評価点で電場を計算する。
  !! @param[in] plan 構築済みの FMM 計画。
  !! @param[inout] state 評価に使う FMM state。
  !! @param[in] target_pos 評価点位置 `(3,m)` [m]。
  !! @param[out] e 電場ベクトル `(3,m)` [V/m]。
  subroutine core_eval_points_impl(plan, state, target_pos, e)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(inout) :: state
    real(dp), intent(in) :: target_pos(:, :)
    real(dp), intent(out) :: e(:, :)
    integer(i32) :: i, ntarget

    if (size(target_pos, 1) /= 3) error stop 'FMM core expects target_pos(3,m).'
    if (size(e, 1) /= 3 .or. size(e, 2) /= size(target_pos, 2)) then
      error stop 'FMM eval_points expects e(3,m).'
    end if
    ntarget = int(size(target_pos, 2), i32)

    !$omp parallel do default(none) schedule(static) &
    !$omp   shared(plan, state, target_pos, e, ntarget) private(i)
    do i = 1_i32, ntarget
      call core_eval_point_xyz_impl( &
        plan, state, target_pos(1, i), target_pos(2, i), target_pos(3, i), e(1, i), e(2, i), e(3, i) &
        )
    end do
    !$omp end parallel do
  end subroutine core_eval_points_impl

  !> 非周期計画の全ソース直接和で複数点の電場を計算する。ソース幾何と電荷 `src_q` だけを使う。
  subroutine core_eval_direct_points_impl(plan, src_q, target_pos, e)
    type(fmm_plan_type), intent(in) :: plan
    real(dp), intent(in) :: src_q(:)
    real(dp), intent(in) :: target_pos(:, :)
    real(dp), intent(out) :: e(:, :)
    integer(i32) :: i, ntarget
    real(dp) :: soft2

    if (size(target_pos, 1) /= 3) error stop 'FMM core expects target_pos(3,m).'
    if (size(e, 1) /= 3 .or. size(e, 2) /= size(target_pos, 2)) then
      error stop 'FMM eval_direct_points expects e(3,m).'
    end if
    if (plan%options%use_periodic2) then
      error stop 'FMM exact-direct evaluation requires a non-periodic plan.'
    end if

    e = 0.0_dp
    if (.not. plan%sources_ready) return
    if (size(src_q) /= plan%nsrc) error stop 'FMM eval_direct_points expects src_q(nsrc).'
    ntarget = int(size(target_pos, 2), i32)
    soft2 = plan%options%softening*plan%options%softening

    !$omp parallel do default(none) schedule(static) &
    !$omp   shared(plan, src_q, target_pos, e, ntarget, soft2) private(i)
    do i = 1_i32, ntarget
      call eval_direct_all_sources_scalar( &
        plan, src_q, target_pos(1, i), target_pos(2, i), target_pos(3, i), soft2, e(1, i), e(2, i), e(3, i) &
        )
    end do
    !$omp end parallel do
  end subroutine core_eval_direct_points_impl

  !> 1 点で電場を計算する。
  !! @param[in] plan 構築済みの FMM 計画。
  !! @param[inout] state 評価に使う FMM state。
  !! @param[in] r 評価点位置 `(x,y,z)` [m]。
  !! @param[out] e 電場ベクトル `(x,y,z)` [V/m]。
  subroutine core_eval_point_impl(plan, state, r, e, skip_k0, leaf_hint)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(inout) :: state
    real(dp), intent(in) :: r(3)
    real(dp), intent(out) :: e(3)
    logical, intent(in), optional :: skip_k0
    integer(i32), intent(inout), optional :: leaf_hint

    call core_eval_point_xyz_impl(plan, state, r(1), r(2), r(3), e(1), e(2), e(3), skip_k0=skip_k0, leaf_hint=leaf_hint)
  end subroutine core_eval_point_impl

  !> 複数の評価点で電位を計算する。
  !! @param[in] plan 構築済みの FMM 計画。
  !! @param[inout] state 評価に使う FMM state。
  !! @param[in] target_pos 評価点位置 `(3,m)` [m]。
  !! @param[out] phi 電位 `(m)` [V]（`k_coulomb` は含まない）。
  subroutine core_eval_potential_points_impl(plan, state, target_pos, phi)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(inout) :: state
    real(dp), intent(in) :: target_pos(:, :)
    real(dp), intent(out) :: phi(:)
    integer(i32) :: i, ntarget

    if (size(target_pos, 1) /= 3) error stop 'FMM core expects target_pos(3,m).'
    if (size(phi) /= size(target_pos, 2)) then
      error stop 'FMM eval_potential_points expects phi(m).'
    end if
    ntarget = int(size(target_pos, 2), i32)

    !$omp parallel do default(none) schedule(static) &
    !$omp   shared(plan, state, target_pos, phi, ntarget) private(i)
    do i = 1_i32, ntarget
      call core_eval_potential_point_xyz_impl( &
        plan, state, target_pos(1, i), target_pos(2, i), target_pos(3, i), phi(i) &
        )
    end do
    !$omp end parallel do
  end subroutine core_eval_potential_points_impl

  !> 非周期計画の全ソース直接和で複数点の電位を計算する。ソース幾何と電荷 `src_q` だけを使う。
  subroutine core_eval_direct_potential_points_impl(plan, src_q, target_pos, phi)
    type(fmm_plan_type), intent(in) :: plan
    real(dp), intent(in) :: src_q(:)
    real(dp), intent(in) :: target_pos(:, :)
    real(dp), intent(out) :: phi(:)
    integer(i32) :: i, ntarget
    real(dp) :: soft2

    if (size(target_pos, 1) /= 3) error stop 'FMM core expects target_pos(3,m).'
    if (size(phi) /= size(target_pos, 2)) then
      error stop 'FMM eval_direct_potential_points expects phi(m).'
    end if
    if (plan%options%use_periodic2) then
      error stop 'FMM exact-direct evaluation requires a non-periodic plan.'
    end if

    phi = 0.0_dp
    if (.not. plan%sources_ready) return
    if (size(src_q) /= plan%nsrc) error stop 'FMM eval_direct_potential_points expects src_q(nsrc).'
    ntarget = int(size(target_pos, 2), i32)
    soft2 = plan%options%softening*plan%options%softening

    !$omp parallel do default(none) schedule(static) &
    !$omp   shared(plan, src_q, target_pos, phi, ntarget, soft2) private(i)
    do i = 1_i32, ntarget
      call eval_direct_all_sources_potential_scalar( &
        plan, src_q, target_pos(1, i), target_pos(2, i), target_pos(3, i), soft2, phi(i) &
        )
    end do
    !$omp end parallel do
  end subroutine core_eval_direct_potential_points_impl

  !> 1 点で電位を計算する。
  !! @param[in] plan 構築済みの FMM 計画。
  !! @param[inout] state 評価に使う FMM state。
  !! @param[in] r 評価点位置 `(x,y,z)` [m]。
  !! @param[out] phi 電位 [V]（`k_coulomb` は含まない）。
  subroutine core_eval_potential_point_impl(plan, state, r, phi, skip_k0, leaf_hint)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(inout) :: state
    real(dp), intent(in) :: r(3)
    real(dp), intent(out) :: phi
    logical, intent(in), optional :: skip_k0
    integer(i32), intent(inout), optional :: leaf_hint

    call core_eval_potential_point_xyz_impl(plan, state, r(1), r(2), r(3), phi, skip_k0=skip_k0, leaf_hint=leaf_hint)
  end subroutine core_eval_potential_point_impl

  !> 1 点評価の本体処理を行う。
  subroutine core_eval_point_xyz_impl(plan, state, rx, ry, rz, ex, ey, ez, skip_k0, leaf_hint)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(inout) :: state
    real(dp), intent(in) :: rx, ry, rz
    real(dp), intent(out) :: ex, ey, ez
    logical, intent(in), optional :: skip_k0
    integer(i32), intent(inout), optional :: leaf_hint
    integer(i32) :: leaf_node, leaf_slot
    integer(i32) :: axes(2)
    real(dp) :: rt(3), soft2, leaf_center(3)
    logical :: skip_k0_val, hint_hit

    ex = 0.0d0
    ey = 0.0d0
    ez = 0.0d0
    if (.not. plan%built .or. .not. state%ready) return

    rt = [rx, ry, rz]
    if (plan%options%use_periodic2) call wrap_periodic2_point(plan, rt)
    soft2 = plan%options%softening*plan%options%softening
    hint_hit = .false.
    if (present(leaf_hint) .and. plan%target_tree_ready) then
      if (leaf_hint > 0_i32 .and. leaf_hint <= plan%target_tree%nnode) then
        if (plan%target_tree%child_count(leaf_hint) <= 0_i32) then
          leaf_center = plan%target_tree%node_center(:, leaf_hint)
          if (abs(rt(1) - leaf_center(1)) <= plan%target_tree%node_half_size(1, leaf_hint) .and. &
              abs(rt(2) - leaf_center(2)) <= plan%target_tree%node_half_size(2, leaf_hint) .and. &
              abs(rt(3) - leaf_center(3)) <= plan%target_tree%node_half_size(3, leaf_hint)) then
            leaf_node = leaf_hint
            hint_hit = .true.
          end if
        end if
      end if
    end if
    if (.not. hint_hit) then
      call locate_target_leaf(plan, rt, leaf_node, leaf_center)
      if (present(leaf_hint)) leaf_hint = leaf_node
    end if
    leaf_slot = 0_i32
    if (leaf_node > 0_i32) leaf_slot = plan%leaf_slot_of_node(leaf_node)
    if (leaf_slot <= 0_i32) then
      call apply_direct_fallback_field(plan, state, rt, soft2, ex, ey, ez)
      return
    end if

    call accumulate_leaf_local_expansion(plan, state, leaf_node, leaf_slot, leaf_center, rt, ex, ey, ez)
    if (plan%periodic_operator%ready) then
      if (plan%leaf_anchor(leaf_slot) == 0_i32) then
        call accumulate_anchor_local_expansion(plan, state, rt, ex, ey, ez)
      end if
    end if
    axes = active_periodic_axes(plan)
    call accumulate_near_direct_field(plan, state, leaf_slot, rt, soft2, axes, ex, ey, ez)
    skip_k0_val = .false.
    if (present(skip_k0)) skip_k0_val = skip_k0
    call subtract_cached_periodic_k0_field(plan, state, rt, skip_k0_val, ex, ey, ez)
  end subroutine core_eval_point_xyz_impl

  !> 1 点評価の電位本体処理を行う。
  subroutine core_eval_potential_point_xyz_impl(plan, state, rx, ry, rz, phi, skip_k0, leaf_hint)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(inout) :: state
    real(dp), intent(in) :: rx, ry, rz
    real(dp), intent(out) :: phi
    logical, intent(in), optional :: skip_k0
    integer(i32), intent(inout), optional :: leaf_hint
    integer(i32) :: leaf_node, leaf_slot
    integer(i32) :: axes(2)
    real(dp) :: rt(3), soft2, leaf_center(3)
    logical :: skip_k0_val, hint_hit

    phi = 0.0d0
    if (.not. plan%built .or. .not. state%ready) return

    rt = [rx, ry, rz]
    if (plan%options%use_periodic2) call wrap_periodic2_point(plan, rt)
    soft2 = plan%options%softening*plan%options%softening
    hint_hit = .false.
    if (present(leaf_hint) .and. plan%target_tree_ready) then
      if (leaf_hint > 0_i32 .and. leaf_hint <= plan%target_tree%nnode) then
        if (plan%target_tree%child_count(leaf_hint) <= 0_i32) then
          leaf_center = plan%target_tree%node_center(:, leaf_hint)
          if (abs(rt(1) - leaf_center(1)) <= plan%target_tree%node_half_size(1, leaf_hint) .and. &
              abs(rt(2) - leaf_center(2)) <= plan%target_tree%node_half_size(2, leaf_hint) .and. &
              abs(rt(3) - leaf_center(3)) <= plan%target_tree%node_half_size(3, leaf_hint)) then
            leaf_node = leaf_hint
            hint_hit = .true.
          end if
        end if
      end if
    end if
    if (.not. hint_hit) then
      call locate_target_leaf(plan, rt, leaf_node, leaf_center)
      if (present(leaf_hint)) leaf_hint = leaf_node
    end if
    leaf_slot = 0_i32
    if (leaf_node > 0_i32) leaf_slot = plan%leaf_slot_of_node(leaf_node)
    if (leaf_slot <= 0_i32) then
      call apply_direct_fallback_potential(plan, state, rt, soft2, phi)
      return
    end if

    call accumulate_leaf_local_potential_expansion(plan, state, leaf_node, leaf_slot, leaf_center, rt, phi)
    if (plan%periodic_operator%ready) then
      if (plan%leaf_anchor(leaf_slot) == 0_i32) then
        call accumulate_anchor_local_potential_expansion(plan, state, rt, phi)
      end if
    end if
    axes = active_periodic_axes(plan)
    call accumulate_near_direct_potential(plan, state, leaf_slot, rt, soft2, axes, phi)
    skip_k0_val = .false.
    if (present(skip_k0)) skip_k0_val = skip_k0
    call subtract_cached_periodic_k0_potential(plan, state, rt, skip_k0_val, phi)
  end subroutine core_eval_potential_point_xyz_impl

  subroutine subtract_cached_periodic_k0_field(plan, state, rt, skip_k0, ex, ey, ez)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(in) :: state
    real(dp), intent(in) :: rt(3)
    logical, intent(in) :: skip_k0
    real(dp), intent(inout) :: ex, ey, ez
    real(dp) :: field_si, shell_slope, delta
    integer(i32) :: fa

    if (.not. plan%periodic_k0_ready) return
    fa = plan%periodic_k0_free_axis
    call eval_periodic_shell_mean_slope(plan%periodic_shell_mean, state%periodic_shell_mean_state, rt(fa), shell_slope)
    delta = shell_slope
    if (.not. skip_k0) then
      call eval_periodic_zero_mode_field( &
        plan%periodic_k0_plan, state%periodic_k0_state, rt(fa), zero_mode_trace_plus, field_si &
        )
      delta = delta - field_si/k_coulomb
    end if
    if (fa == 3_i32) then
      ez = ez + delta
    else if (fa == 2_i32) then
      ey = ey + delta
    else
      ex = ex + delta
    end if
  end subroutine subtract_cached_periodic_k0_field

  subroutine subtract_cached_periodic_k0_potential(plan, state, rt, skip_k0, phi)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(in) :: state
    real(dp), intent(in) :: rt(3)
    logical, intent(in) :: skip_k0
    real(dp), intent(inout) :: phi
    real(dp) :: potential_si, shell_value
    integer(i32) :: fa

    if (.not. plan%periodic_k0_ready) return
    fa = plan%periodic_k0_free_axis
    call eval_periodic_shell_mean_value(plan%periodic_shell_mean, state%periodic_shell_mean_state, rt(fa), shell_value)
    phi = phi - shell_value
    if (.not. skip_k0) then
      call eval_periodic_zero_mode_potential(plan%periodic_k0_plan, state%periodic_k0_state, rt(fa), potential_si)
      phi = phi - potential_si/k_coulomb
    end if
  end subroutine subtract_cached_periodic_k0_potential

  subroutine apply_direct_fallback_field(plan, state, rt, soft2, ex, ey, ez)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(in) :: state
    real(dp), intent(in) :: rt(3)
    real(dp), intent(in) :: soft2
    real(dp), intent(inout) :: ex, ey, ez

    if (use_periodic2_cached_kneq0(plan)) then
      error stop 'cached_kneq0 evaluation requires targets inside the configured target box.'
    end if
    call eval_direct_all_sources_scalar(plan, state%src_q, rt(1), rt(2), rt(3), soft2, ex, ey, ez)
  end subroutine apply_direct_fallback_field

  subroutine apply_direct_fallback_potential(plan, state, rt, soft2, phi)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(in) :: state
    real(dp), intent(in) :: rt(3)
    real(dp), intent(in) :: soft2
    real(dp), intent(inout) :: phi

    if (use_periodic2_cached_kneq0(plan)) then
      error stop 'cached_kneq0 potential evaluation requires targets inside the configured target box.'
    end if
    call eval_direct_all_sources_potential_scalar(plan, state%src_q, rt(1), rt(2), rt(3), soft2, phi)
  end subroutine apply_direct_fallback_potential

  subroutine accumulate_leaf_local_expansion(plan, state, leaf_node, leaf_slot, leaf_center, rt, ex, ey, ez)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(in) :: state
    integer(i32), intent(in) :: leaf_node, leaf_slot
    real(dp), intent(in) :: leaf_center(3), rt(3)
    real(dp), intent(inout) :: ex, ey, ez
    real(dp) :: x, y, z, x2, y2, z2, m(20)

    if (state%leaf_local_active(leaf_slot) == 0_i32) return
    if (plan%options%order == 4_i32 .and. allocated(state%leaf_e_coeff)) then
      x = rt(1) - leaf_center(1); y = rt(2) - leaf_center(2); z = rt(3) - leaf_center(3)
      x2 = x*x; y2 = y*y; z2 = z*z
      m(1) = 1.0_dp
      m(2) = z; m(3) = y; m(4) = x
      m(5) = z2; m(6) = y*z; m(7) = y2; m(8) = x*z; m(9) = x*y; m(10) = x2
      m(11) = z2*z; m(12) = y*z2; m(13) = y2*z; m(14) = y2*y
      m(15) = x*z2; m(16) = x*m(6); m(17) = x*y2
      m(18) = x2*z; m(19) = x2*y; m(20) = x2*x
      ex = ex + dot_product(m, state%leaf_e_coeff(:, 1, leaf_slot))
      ey = ey + dot_product(m, state%leaf_e_coeff(:, 2, leaf_slot))
      ez = ez + dot_product(m, state%leaf_e_coeff(:, 3, leaf_slot))
      return
    end if
    call accumulate_local_expansion_general(plan, state%local(:, leaf_node), leaf_center, rt, ex, ey, ez)
  end subroutine accumulate_leaf_local_expansion

  subroutine accumulate_leaf_local_potential_expansion(plan, state, leaf_node, leaf_slot, leaf_center, rt, phi)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(in) :: state
    integer(i32), intent(in) :: leaf_node, leaf_slot
    real(dp), intent(in) :: leaf_center(3), rt(3)
    real(dp), intent(inout) :: phi
    real(dp) :: x, y, z, x2, y2, z2, m(35)

    if (state%leaf_local_active(leaf_slot) == 0_i32) return
    if (plan%options%order == 4_i32 .and. allocated(state%leaf_phi_coeff)) then
      x = rt(1) - leaf_center(1); y = rt(2) - leaf_center(2); z = rt(3) - leaf_center(3)
      x2 = x*x; y2 = y*y; z2 = z*z
      m(1) = 1.0_dp
      m(2) = z; m(3) = y; m(4) = x
      m(5) = z2; m(6) = y*z; m(7) = y2; m(8) = x*z; m(9) = x*y; m(10) = x2
      m(11) = z2*z; m(12) = y*z2; m(13) = y2*z; m(14) = y2*y
      m(15) = x*z2; m(16) = x*m(6); m(17) = x*y2
      m(18) = x2*z; m(19) = x2*y; m(20) = x2*x
      m(21) = z2*z2; m(22) = y*m(11); m(23) = y2*z2; m(24) = m(14)*z; m(25) = y2*y2
      m(26) = x*m(11); m(27) = x*m(12); m(28) = x*m(13); m(29) = x*m(14)
      m(30) = x2*z2; m(31) = x2*m(6); m(32) = x2*y2
      m(33) = m(20)*z; m(34) = m(20)*y; m(35) = x2*x2
      phi = phi + dot_product(m, state%leaf_phi_coeff(:, leaf_slot))
      return
    end if
    call accumulate_local_potential_general(plan, state%local(:, leaf_node), leaf_center, rt, phi)
  end subroutine accumulate_leaf_local_potential_expansion

  !> General-order fallback kept out of the hot order-4 routines so GCC does not heap-allocate xpow/ypow/zpow.
  subroutine accumulate_local_expansion_general(plan, local_vec, center, rt, ex, ey, ez)
    type(fmm_plan_type), intent(in) :: plan
    real(dp), intent(in) :: local_vec(:), center(3), rt(3)
    real(dp), intent(inout) :: ex, ey, ez
    integer(i32) :: order, term_idx
    real(dp) :: dr(3), monomial
    real(dp) :: xpow(0:max(0_i32, plan%options%order)), ypow(0:max(0_i32, plan%options%order))
    real(dp) :: zpow(0:max(0_i32, plan%options%order))

    order = active_local_expansion_order(plan)
    if (order <= 0_i32 .or. plan%eval_term_count <= 0_i32) return
    dr = rt - center
    call build_axis_powers(dr, order, xpow, ypow, zpow)
    do term_idx = 1_i32, plan%eval_term_count
      monomial = xpow(plan%eval_exp(1, term_idx))*ypow(plan%eval_exp(2, term_idx)) &
                 *zpow(plan%eval_exp(3, term_idx))*plan%eval_inv_factorial(term_idx)
      ex = ex - local_vec(plan%eval_deriv_idx(1, term_idx))*monomial
      ey = ey - local_vec(plan%eval_deriv_idx(2, term_idx))*monomial
      ez = ez - local_vec(plan%eval_deriv_idx(3, term_idx))*monomial
    end do
  end subroutine accumulate_local_expansion_general

  subroutine accumulate_local_potential_general(plan, local_vec, center, rt, phi)
    type(fmm_plan_type), intent(in) :: plan
    real(dp), intent(in) :: local_vec(:), center(3), rt(3)
    real(dp), intent(inout) :: phi
    integer(i32) :: order, alpha_idx
    real(dp) :: dr(3), monomial
    real(dp) :: xpow(0:max(0_i32, plan%options%order)), ypow(0:max(0_i32, plan%options%order))
    real(dp) :: zpow(0:max(0_i32, plan%options%order))

    order = active_local_expansion_order(plan)
    dr = rt - center
    call build_axis_powers(dr, order, xpow, ypow, zpow)
    do alpha_idx = 1_i32, plan%ncoef
      monomial = xpow(plan%alpha(1, alpha_idx))*ypow(plan%alpha(2, alpha_idx)) &
                 *zpow(plan%alpha(3, alpha_idx))/plan%alpha_factorial(alpha_idx)
      phi = phi + local_vec(alpha_idx)*monomial
    end do
  end subroutine accumulate_local_potential_general

  !> cached_kneq0 の遠方補正: 点を含む anchor 格子セルの番号と中心。box の外の点は端の anchor に寄せる。
  pure subroutine locate_periodic_anchor(plan, rt, anchor, center)
    type(fmm_plan_type), intent(in) :: plan
    real(dp), intent(in) :: rt(3)
    integer(i32), intent(out) :: anchor
    real(dp), intent(out) :: center(3)
    integer(i32) :: cells(3), index3(3)

    cells = plan%options%periodic_operator_anchor_cells
    index3 = min(cells - 1_i32, max(0_i32, floor((rt - plan%options%target_box_min) &
                                                 *plan%periodic_operator%anchor_inv_cell, kind=i32)))
    anchor = 1_i32 + index3(1) + cells(1)*(index3(2) + cells(2)*index3(3))
    center = plan%periodic_operator%anchor_center(:, anchor)
  end subroutine locate_periodic_anchor

  !> 遠方補正の anchor 局所展開の電場を加える。
  subroutine accumulate_anchor_local_expansion(plan, state, rt, ex, ey, ez)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(in) :: state
    real(dp), intent(in) :: rt(3)
    real(dp), intent(inout) :: ex, ey, ez
    integer(i32) :: anchor
    real(dp) :: center(3), x, y, z, x2, y2, z2, m(20)

    if (.not. plan%periodic_operator%ready) return
    if (.not. allocated(state%anchor_local)) return
    call locate_periodic_anchor(plan, rt, anchor, center)
    if (state%anchor_local_active(anchor) == 0_i32) return
    if (plan%options%order == 4_i32 .and. allocated(state%anchor_e_coeff)) then
      x = rt(1) - center(1); y = rt(2) - center(2); z = rt(3) - center(3)
      x2 = x*x; y2 = y*y; z2 = z*z
      m(1) = 1.0_dp
      m(2) = z; m(3) = y; m(4) = x
      m(5) = z2; m(6) = y*z; m(7) = y2; m(8) = x*z; m(9) = x*y; m(10) = x2
      m(11) = z2*z; m(12) = y*z2; m(13) = y2*z; m(14) = y2*y
      m(15) = x*z2; m(16) = x*m(6); m(17) = x*y2
      m(18) = x2*z; m(19) = x2*y; m(20) = x2*x
      ex = ex + dot_product(m, state%anchor_e_coeff(:, 1, anchor))
      ey = ey + dot_product(m, state%anchor_e_coeff(:, 2, anchor))
      ez = ez + dot_product(m, state%anchor_e_coeff(:, 3, anchor))
      return
    end if
    call accumulate_local_expansion_general(plan, state%anchor_local(:, anchor), center, rt, ex, ey, ez)
  end subroutine accumulate_anchor_local_expansion

  !> 遠方補正の anchor 局所展開の電位を加える。
  subroutine accumulate_anchor_local_potential_expansion(plan, state, rt, phi)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(in) :: state
    real(dp), intent(in) :: rt(3)
    real(dp), intent(inout) :: phi
    integer(i32) :: anchor
    real(dp) :: center(3), x, y, z, x2, y2, z2, m(35)

    if (.not. plan%periodic_operator%ready) return
    if (.not. allocated(state%anchor_local)) return
    call locate_periodic_anchor(plan, rt, anchor, center)
    if (state%anchor_local_active(anchor) == 0_i32) return
    if (plan%options%order == 4_i32 .and. allocated(state%anchor_phi_coeff)) then
      x = rt(1) - center(1); y = rt(2) - center(2); z = rt(3) - center(3)
      x2 = x*x; y2 = y*y; z2 = z*z
      m(1) = 1.0_dp
      m(2) = z; m(3) = y; m(4) = x
      m(5) = z2; m(6) = y*z; m(7) = y2; m(8) = x*z; m(9) = x*y; m(10) = x2
      m(11) = z2*z; m(12) = y*z2; m(13) = y2*z; m(14) = y2*y
      m(15) = x*z2; m(16) = x*m(6); m(17) = x*y2
      m(18) = x2*z; m(19) = x2*y; m(20) = x2*x
      m(21) = z2*z2; m(22) = y*m(11); m(23) = y2*z2; m(24) = m(14)*z; m(25) = y2*y2
      m(26) = x*m(11); m(27) = x*m(12); m(28) = x*m(13); m(29) = x*m(14)
      m(30) = x2*z2; m(31) = x2*m(6); m(32) = x2*y2
      m(33) = m(20)*z; m(34) = m(20)*y; m(35) = x2*x2
      phi = phi + dot_product(m, state%anchor_phi_coeff(:, anchor))
      return
    end if
    call accumulate_local_potential_general(plan, state%anchor_local(:, anchor), center, rt, phi)
  end subroutine accumulate_anchor_local_potential_expansion

  pure function active_local_expansion_order(plan) result(order)
    type(fmm_plan_type), intent(in) :: plan
    integer(i32) :: order

    order = plan%options%order
  end function active_local_expansion_order

  pure function active_periodic_axes(plan) result(axes)
    type(fmm_plan_type), intent(in) :: plan
    integer(i32) :: axes(2)

    axes = 0_i32
    if (plan%options%use_periodic2) axes = plan%options%periodic_axes
  end function active_periodic_axes

  subroutine accumulate_near_direct_field(plan, state, leaf_slot, rt, soft2, axes, ex, ey, ez)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(in) :: state
    integer(i32), intent(in) :: leaf_slot
    real(dp), intent(in) :: rt(3)
    real(dp), intent(in) :: soft2
    integer(i32), intent(in) :: axes(2)
    real(dp), intent(inout) :: ex, ey, ez
    integer(i32) :: near_pos, idx, axis1, axis2
    integer(i32) :: near_source_begin, near_source_end, p0_begin, p0_end, pt_begin, pt_end
    real(dp) :: shift1, shift2, target_local(3)

    if (leaf_slot <= 0_i32) return
    if (state%near_leaf_active(leaf_slot) == 0_i32) return

    if (plan%panel_source .and. plan%options%near_field_single) then
      p0_begin = plan%near_panels_sp%p0_start(leaf_slot)
      p0_end = plan%near_panels_sp%p0_start(leaf_slot + 1_i32) - 1_i32
      pt_begin = plan%near_panels_sp%pt_start(leaf_slot)
      pt_end = plan%near_panels_sp%pt_start(leaf_slot + 1_i32) - 1_i32
      target_local = rt - plan%near_panels_sp%leaf_center(:, leaf_slot)
      if (p0_end >= p0_begin) then
        call panel_field_sum_soa_sp( &
          p0_end - p0_begin + 1_i32, &
          plan%near_panels_sp%vx1(p0_begin), plan%near_panels_sp%vy1(p0_begin), plan%near_panels_sp%vz1(p0_begin), &
          plan%near_panels_sp%vx2(p0_begin), plan%near_panels_sp%vy2(p0_begin), plan%near_panels_sp%vz2(p0_begin), &
          plan%near_panels_sp%vx3(p0_begin), plan%near_panels_sp%vy3(p0_begin), plan%near_panels_sp%vz3(p0_begin), &
          plan%near_panels_sp%nx(p0_begin), plan%near_panels_sp%ny(p0_begin), plan%near_panels_sp%nz(p0_begin), &
          plan%near_panels_sp%two_area(p0_begin), plan%near_panels_sp%plane_tol(p0_begin), &
          plan%near_panels_sp%edge1(p0_begin), plan%near_panels_sp%edge2(p0_begin), plan%near_panels_sp%edge3(p0_begin), &
          plan%near_panels_sp%ox1(p0_begin), plan%near_panels_sp%oy1(p0_begin), plan%near_panels_sp%oz1(p0_begin), &
          plan%near_panels_sp%ox2(p0_begin), plan%near_panels_sp%oy2(p0_begin), plan%near_panels_sp%oz2(p0_begin), &
          plan%near_panels_sp%ox3(p0_begin), plan%near_panels_sp%oy3(p0_begin), plan%near_panels_sp%oz3(p0_begin), &
          state%near_p0_sigma(p0_begin), state%near_p0_scale, plan%near_panels_sp%p0_src_idx(p0_begin), &
          state%src_q, plan%panel_geometry, axes, plan%near_panels_sp%p0_shift1(p0_begin), &
          plan%near_panels_sp%p0_shift2(p0_begin), target_local, rt, ex, ey, ez &
          )
      end if
      if (pt_end >= pt_begin) then
        call point_field_sum_soa_sp( &
          pt_end - pt_begin + 1_i32, plan%near_panels_sp%pt_x(pt_begin), plan%near_panels_sp%pt_y(pt_begin), &
          plan%near_panels_sp%pt_z(pt_begin), state%near_pt_q(pt_begin), state%near_q_scale, target_local, ex, ey, ez &
          )
      end if
      return
    end if
    near_source_begin = plan%near_source_start(leaf_slot)
    near_source_end = plan%near_source_start(leaf_slot + 1_i32) - 1_i32
    if (near_source_end < near_source_begin) return
    if (plan%panel_source) then
      call panel_field_sum_soa_dp( &
        near_source_end - near_source_begin + 1_i32, &
        plan%near_panels%vx1(near_source_begin), plan%near_panels%vy1(near_source_begin), plan%near_panels%vz1(near_source_begin), &
        plan%near_panels%vx2(near_source_begin), plan%near_panels%vy2(near_source_begin), plan%near_panels%vz2(near_source_begin), &
        plan%near_panels%vx3(near_source_begin), plan%near_panels%vy3(near_source_begin), plan%near_panels%vz3(near_source_begin), &
        plan%near_panels%nx(near_source_begin), plan%near_panels%ny(near_source_begin), plan%near_panels%nz(near_source_begin), &
        plan%near_panels%two_area(near_source_begin), plan%near_panels%plane_tol(near_source_begin), &
        plan%near_panels%edge1(near_source_begin), plan%near_panels%edge2(near_source_begin), &
        plan%near_panels%edge3(near_source_begin), &
        plan%near_panels%ox1(near_source_begin), plan%near_panels%oy1(near_source_begin), plan%near_panels%oz1(near_source_begin), &
        plan%near_panels%ox2(near_source_begin), plan%near_panels%oy2(near_source_begin), plan%near_panels%oz2(near_source_begin), &
        plan%near_panels%ox3(near_source_begin), plan%near_panels%oy3(near_source_begin), plan%near_panels%oz3(near_source_begin), &
        state%near_dp_sigma(near_source_begin), plan%near_source_idx(near_source_begin), state%src_q, plan%panel_geometry, &
        rt, ex, ey, ez &
        )
      return
    end if

    if (plan%options%use_periodic2) then
      axis1 = axes(1)
      axis2 = axes(2)
      do near_pos = near_source_begin, near_source_end
        idx = plan%near_source_idx(near_pos)
        shift1 = plan%near_source_shift1(near_pos)
        shift2 = plan%near_source_shift2(near_pos)
        call accumulate_point_charge_shifted_field( &
          state%src_q(idx), plan%src_pos(1, idx), plan%src_pos(2, idx), plan%src_pos(3, idx), shift1, shift2, &
          axis1, axis2, rt(1), rt(2), rt(3), soft2, ex, ey, ez &
          )
      end do
    else
      do near_pos = near_source_begin, near_source_end
        idx = plan%near_source_idx(near_pos)
        call accumulate_point_charge_field( &
          state%src_q(idx), plan%src_pos(1, idx), plan%src_pos(2, idx), plan%src_pos(3, idx), &
          rt(1), rt(2), rt(3), soft2, ex, ey, ez &
          )
      end do
    end if
  end subroutine accumulate_near_direct_field

  subroutine accumulate_near_direct_potential(plan, state, leaf_slot, rt, soft2, axes, phi)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(in) :: state
    integer(i32), intent(in) :: leaf_slot
    real(dp), intent(in) :: rt(3)
    real(dp), intent(in) :: soft2
    integer(i32), intent(in) :: axes(2)
    real(dp), intent(inout) :: phi
    integer(i32) :: near_pos, idx, axis1, axis2
    integer(i32) :: near_source_begin, near_source_end, p0_begin, p0_end, pt_begin, pt_end
    real(dp) :: shift1, shift2, target_local(3)

    if (leaf_slot <= 0_i32) return
    if (state%near_leaf_active(leaf_slot) == 0_i32) return

    if (plan%panel_source .and. plan%options%near_field_single) then
      p0_begin = plan%near_panels_sp%p0_start(leaf_slot)
      p0_end = plan%near_panels_sp%p0_start(leaf_slot + 1_i32) - 1_i32
      pt_begin = plan%near_panels_sp%pt_start(leaf_slot)
      pt_end = plan%near_panels_sp%pt_start(leaf_slot + 1_i32) - 1_i32
      target_local = rt - plan%near_panels_sp%leaf_center(:, leaf_slot)
      if (p0_end >= p0_begin) then
        call panel_potential_sum_soa_sp( &
          p0_end - p0_begin + 1_i32, &
          plan%near_panels_sp%vx1(p0_begin), plan%near_panels_sp%vy1(p0_begin), plan%near_panels_sp%vz1(p0_begin), &
          plan%near_panels_sp%vx2(p0_begin), plan%near_panels_sp%vy2(p0_begin), plan%near_panels_sp%vz2(p0_begin), &
          plan%near_panels_sp%vx3(p0_begin), plan%near_panels_sp%vy3(p0_begin), plan%near_panels_sp%vz3(p0_begin), &
          plan%near_panels_sp%nx(p0_begin), plan%near_panels_sp%ny(p0_begin), plan%near_panels_sp%nz(p0_begin), &
          plan%near_panels_sp%two_area(p0_begin), plan%near_panels_sp%plane_tol(p0_begin), &
          plan%near_panels_sp%edge1(p0_begin), plan%near_panels_sp%edge2(p0_begin), plan%near_panels_sp%edge3(p0_begin), &
          plan%near_panels_sp%ox1(p0_begin), plan%near_panels_sp%oy1(p0_begin), plan%near_panels_sp%oz1(p0_begin), &
          plan%near_panels_sp%ox2(p0_begin), plan%near_panels_sp%oy2(p0_begin), plan%near_panels_sp%oz2(p0_begin), &
          plan%near_panels_sp%ox3(p0_begin), plan%near_panels_sp%oy3(p0_begin), plan%near_panels_sp%oz3(p0_begin), &
          state%near_p0_sigma(p0_begin), state%near_p0_scale, plan%near_panels_sp%p0_src_idx(p0_begin), &
          state%src_q, plan%panel_geometry, axes, plan%near_panels_sp%p0_shift1(p0_begin), &
          plan%near_panels_sp%p0_shift2(p0_begin), target_local, rt, phi &
          )
      end if
      if (pt_end >= pt_begin) then
        call point_potential_sum_soa_sp( &
          pt_end - pt_begin + 1_i32, plan%near_panels_sp%pt_x(pt_begin), plan%near_panels_sp%pt_y(pt_begin), &
          plan%near_panels_sp%pt_z(pt_begin), state%near_pt_q(pt_begin), state%near_q_scale, target_local, phi &
          )
      end if
      return
    end if
    near_source_begin = plan%near_source_start(leaf_slot)
    near_source_end = plan%near_source_start(leaf_slot + 1_i32) - 1_i32
    if (near_source_end < near_source_begin) return
    if (plan%panel_source) then
      call panel_potential_sum_soa_dp( &
        near_source_end - near_source_begin + 1_i32, &
        plan%near_panels%vx1(near_source_begin), plan%near_panels%vy1(near_source_begin), plan%near_panels%vz1(near_source_begin), &
        plan%near_panels%vx2(near_source_begin), plan%near_panels%vy2(near_source_begin), plan%near_panels%vz2(near_source_begin), &
        plan%near_panels%vx3(near_source_begin), plan%near_panels%vy3(near_source_begin), plan%near_panels%vz3(near_source_begin), &
        plan%near_panels%nx(near_source_begin), plan%near_panels%ny(near_source_begin), plan%near_panels%nz(near_source_begin), &
        plan%near_panels%two_area(near_source_begin), plan%near_panels%plane_tol(near_source_begin), &
        plan%near_panels%edge1(near_source_begin), plan%near_panels%edge2(near_source_begin), &
        plan%near_panels%edge3(near_source_begin), &
        plan%near_panels%ox1(near_source_begin), plan%near_panels%oy1(near_source_begin), plan%near_panels%oz1(near_source_begin), &
        plan%near_panels%ox2(near_source_begin), plan%near_panels%oy2(near_source_begin), plan%near_panels%oz2(near_source_begin), &
        plan%near_panels%ox3(near_source_begin), plan%near_panels%oy3(near_source_begin), plan%near_panels%oz3(near_source_begin), &
        state%near_dp_sigma(near_source_begin), plan%near_source_idx(near_source_begin), state%src_q, plan%panel_geometry, &
        rt, phi &
        )
      return
    end if

    if (plan%options%use_periodic2) then
      axis1 = axes(1)
      axis2 = axes(2)
      do near_pos = near_source_begin, near_source_end
        idx = plan%near_source_idx(near_pos)
        shift1 = plan%near_source_shift1(near_pos)
        shift2 = plan%near_source_shift2(near_pos)
        call accumulate_point_charge_shifted_potential( &
          state%src_q(idx), plan%src_pos(1, idx), plan%src_pos(2, idx), plan%src_pos(3, idx), shift1, shift2, &
          axis1, axis2, rt(1), rt(2), rt(3), soft2, phi &
          )
      end do
    else
      do near_pos = near_source_begin, near_source_end
        idx = plan%near_source_idx(near_pos)
        call accumulate_point_charge_potential( &
          state%src_q(idx), plan%src_pos(1, idx), plan%src_pos(2, idx), plan%src_pos(3, idx), &
          rt(1), rt(2), rt(3), soft2, phi &
          )
      end do
    end if
  end subroutine accumulate_near_direct_potential

  subroutine eval_direct_all_sources_scalar(plan, src_q, tx, ty, tz, soft2, ex, ey, ez)
    type(fmm_plan_type), intent(in) :: plan
    real(dp), intent(in) :: src_q(:)
    real(dp), intent(in) :: tx, ty, tz
    real(dp), intent(in) :: soft2
    real(dp), intent(out) :: ex, ey, ez
    integer(i32) :: idx, axis1, axis2, nshift
    integer(i32) :: axes(2)

    ex = 0.0d0
    ey = 0.0d0
    ez = 0.0d0
    axes = active_periodic_axes(plan)
    axis1 = axes(1)
    axis2 = axes(2)
    if (plan%panel_source) then
      if (plan%options%use_periodic2) then
        nshift = size(plan%shift_axis1)
        do idx = 1_i32, plan%nsrc
          call accumulate_panel_images_field(plan, src_q, idx, [tx, ty, tz], axes, nshift, ex, ey, ez)
        end do
      else
        do idx = 1_i32, plan%nsrc
          call accumulate_panel_shifted_field(plan, src_q, idx, [tx, ty, tz], axes, 0.0_dp, 0.0_dp, ex, ey, ez)
        end do
      end if
      return
    end if
    if (plan%options%use_periodic2) then
      nshift = size(plan%shift_axis1)
      do idx = 1_i32, plan%nsrc
        call accumulate_point_charge_images_field( &
          src_q(idx), plan%src_pos(1, idx), plan%src_pos(2, idx), plan%src_pos(3, idx), &
          tx, ty, tz, soft2, axis1, axis2, plan%shift_axis1, plan%shift_axis2, nshift, ex, ey, ez &
          )
      end do
    else
      do idx = 1_i32, plan%nsrc
        call accumulate_point_charge_field( &
          src_q(idx), plan%src_pos(1, idx), plan%src_pos(2, idx), plan%src_pos(3, idx), &
          tx, ty, tz, soft2, ex, ey, ez &
          )
      end do
    end if
  end subroutine eval_direct_all_sources_scalar

  subroutine eval_direct_all_sources_potential_scalar(plan, src_q, tx, ty, tz, soft2, phi)
    type(fmm_plan_type), intent(in) :: plan
    real(dp), intent(in) :: src_q(:)
    real(dp), intent(in) :: tx, ty, tz
    real(dp), intent(in) :: soft2
    real(dp), intent(out) :: phi
    integer(i32) :: idx, axis1, axis2, nshift
    integer(i32) :: axes(2)

    phi = 0.0d0
    axes = active_periodic_axes(plan)
    axis1 = axes(1)
    axis2 = axes(2)
    if (plan%panel_source) then
      if (plan%options%use_periodic2) then
        nshift = size(plan%shift_axis1)
        do idx = 1_i32, plan%nsrc
          call accumulate_panel_images_potential(plan, src_q, idx, [tx, ty, tz], axes, nshift, phi)
        end do
      else
        do idx = 1_i32, plan%nsrc
          call accumulate_panel_shifted_potential(plan, src_q, idx, [tx, ty, tz], axes, 0.0_dp, 0.0_dp, phi)
        end do
      end if
      return
    end if
    if (plan%options%use_periodic2) then
      nshift = size(plan%shift_axis1)
      do idx = 1_i32, plan%nsrc
        call accumulate_point_charge_images_potential( &
          src_q(idx), plan%src_pos(1, idx), plan%src_pos(2, idx), plan%src_pos(3, idx), &
          tx, ty, tz, soft2, axis1, axis2, plan%shift_axis1, plan%shift_axis2, nshift, phi &
          )
      end do
    else
      do idx = 1_i32, plan%nsrc
        call accumulate_point_charge_potential( &
          src_q(idx), plan%src_pos(1, idx), plan%src_pos(2, idx), plan%src_pos(3, idx), &
          tx, ty, tz, soft2, phi &
          )
      end do
    end if
  end subroutine eval_direct_all_sources_potential_scalar

  subroutine accumulate_panel_images_field(plan, src_q, idx, target, axes, nshift, ex, ey, ez)
    type(fmm_plan_type), intent(in) :: plan
    real(dp), intent(in) :: src_q(:)
    integer(i32), intent(in) :: idx, axes(2), nshift
    real(dp), intent(in) :: target(3)
    real(dp), intent(inout) :: ex, ey, ez
    integer(i32) :: image1, image2

    do image1 = 1_i32, nshift
      do image2 = 1_i32, nshift
        call accumulate_panel_shifted_field( &
          plan, src_q, idx, target, axes, plan%shift_axis1(image1), plan%shift_axis2(image2), ex, ey, ez &
          )
      end do
    end do
  end subroutine accumulate_panel_images_field

  subroutine accumulate_panel_images_potential(plan, src_q, idx, target, axes, nshift, phi)
    type(fmm_plan_type), intent(in) :: plan
    real(dp), intent(in) :: src_q(:)
    integer(i32), intent(in) :: idx, axes(2), nshift
    real(dp), intent(in) :: target(3)
    real(dp), intent(inout) :: phi
    integer(i32) :: image1, image2

    do image1 = 1_i32, nshift
      do image2 = 1_i32, nshift
        call accumulate_panel_shifted_potential( &
          plan, src_q, idx, target, axes, plan%shift_axis1(image1), plan%shift_axis2(image2), phi &
          )
      end do
    end do
  end subroutine accumulate_panel_images_potential

  subroutine accumulate_panel_shifted_field(plan, src_q, idx, target, axes, shift1, shift2, ex, ey, ez)
    type(fmm_plan_type), intent(in) :: plan
    real(dp), intent(in) :: src_q(:)
    integer(i32), intent(in) :: idx, axes(2)
    real(dp), intent(in) :: target(3), shift1, shift2
    real(dp), intent(inout) :: ex, ey, ez
    real(dp) :: potential, field(3)

    if (abs(src_q(idx)) <= tiny(1.0_dp)) return
    call panel_potential_field_translated( &
      plan%panel_geometry(idx), periodic_shift_vector(axes, shift1, shift2), src_q(idx), target, potential, field &
      )
    ex = ex + field(1)/k_coulomb
    ey = ey + field(2)/k_coulomb
    ez = ez + field(3)/k_coulomb
  end subroutine accumulate_panel_shifted_field

  subroutine accumulate_panel_shifted_potential(plan, src_q, idx, target, axes, shift1, shift2, phi)
    type(fmm_plan_type), intent(in) :: plan
    real(dp), intent(in) :: src_q(:)
    integer(i32), intent(in) :: idx, axes(2)
    real(dp), intent(in) :: target(3), shift1, shift2
    real(dp), intent(inout) :: phi
    real(dp) :: potential, field(3)

    if (abs(src_q(idx)) <= tiny(1.0_dp)) return
    call panel_potential_field_translated( &
      plan%panel_geometry(idx), periodic_shift_vector(axes, shift1, shift2), src_q(idx), target, potential, field &
      )
    phi = phi + potential/k_coulomb
  end subroutine accumulate_panel_shifted_potential

  !> Image translation of a source along the periodic axes; zero on the free axis.
  pure function periodic_shift_vector(axes, shift1, shift2) result(shift)
    integer(i32), intent(in) :: axes(2)
    real(dp), intent(in) :: shift1, shift2
    real(dp) :: shift(3)

    shift = 0.0_dp
    if (axes(1) > 0_i32) shift(axes(1)) = shift(axes(1)) + shift1
    if (axes(2) > 0_i32) shift(axes(2)) = shift(axes(2)) + shift2
  end function periodic_shift_vector

  pure subroutine accumulate_point_charge_field(q, sx, sy, sz, tx, ty, tz, soft2, ex, ey, ez)
    real(dp), intent(in) :: q, sx, sy, sz, tx, ty, tz, soft2
    real(dp), intent(inout) :: ex, ey, ez
    real(dp) :: dx, dy, dz, r2, inv_r3

    if (abs(q) <= tiny(1.0d0)) return
    dx = tx - sx
    dy = ty - sy
    dz = tz - sz
    r2 = dx*dx + dy*dy + dz*dz + soft2
    if (r2 <= tiny(1.0d0)) return
    inv_r3 = 1.0d0/(sqrt(r2)*r2)
    ex = ex + q*inv_r3*dx
    ey = ey + q*inv_r3*dy
    ez = ez + q*inv_r3*dz
  end subroutine accumulate_point_charge_field

  pure subroutine accumulate_point_charge_potential(q, sx, sy, sz, tx, ty, tz, soft2, phi)
    real(dp), intent(in) :: q, sx, sy, sz, tx, ty, tz, soft2
    real(dp), intent(inout) :: phi
    real(dp) :: dx, dy, dz, r2

    if (abs(q) <= tiny(1.0d0)) return
    dx = tx - sx
    dy = ty - sy
    dz = tz - sz
    r2 = dx*dx + dy*dy + dz*dz + soft2
    if (r2 <= tiny(1.0d0)) return
    phi = phi + q/sqrt(r2)
  end subroutine accumulate_point_charge_potential

  pure subroutine accumulate_point_charge_images_field( &
    q, sx, sy, sz, tx, ty, tz, soft2, axis1, axis2, shift_axis1, shift_axis2, nshift, ex, ey, ez &
    )
    real(dp), intent(in) :: q, sx, sy, sz, tx, ty, tz, soft2
    integer(i32), intent(in) :: axis1, axis2, nshift
    real(dp), intent(in) :: shift_axis1(:), shift_axis2(:)
    real(dp), intent(inout) :: ex, ey, ez
    integer(i32) :: img_i, img_j
    real(dp) :: sx_img, sy_img, sz_img

    if (abs(q) <= tiny(1.0d0)) return
    do img_i = 1_i32, nshift
      do img_j = 1_i32, nshift
        sx_img = sx
        sy_img = sy
        sz_img = sz
        if (axis1 == 1_i32) sx_img = sx_img + shift_axis1(img_i)
        if (axis1 == 2_i32) sy_img = sy_img + shift_axis1(img_i)
        if (axis1 == 3_i32) sz_img = sz_img + shift_axis1(img_i)
        if (axis2 == 1_i32) sx_img = sx_img + shift_axis2(img_j)
        if (axis2 == 2_i32) sy_img = sy_img + shift_axis2(img_j)
        if (axis2 == 3_i32) sz_img = sz_img + shift_axis2(img_j)
        call accumulate_point_charge_field(q, sx_img, sy_img, sz_img, tx, ty, tz, soft2, ex, ey, ez)
      end do
    end do
  end subroutine accumulate_point_charge_images_field

  pure subroutine accumulate_point_charge_images_potential( &
    q, sx, sy, sz, tx, ty, tz, soft2, axis1, axis2, shift_axis1, shift_axis2, nshift, phi &
    )
    real(dp), intent(in) :: q, sx, sy, sz, tx, ty, tz, soft2
    integer(i32), intent(in) :: axis1, axis2, nshift
    real(dp), intent(in) :: shift_axis1(:), shift_axis2(:)
    real(dp), intent(inout) :: phi
    integer(i32) :: img_i, img_j
    real(dp) :: sx_img, sy_img, sz_img

    if (abs(q) <= tiny(1.0d0)) return
    do img_i = 1_i32, nshift
      do img_j = 1_i32, nshift
        sx_img = sx
        sy_img = sy
        sz_img = sz
        if (axis1 == 1_i32) sx_img = sx_img + shift_axis1(img_i)
        if (axis1 == 2_i32) sy_img = sy_img + shift_axis1(img_i)
        if (axis1 == 3_i32) sz_img = sz_img + shift_axis1(img_i)
        if (axis2 == 1_i32) sx_img = sx_img + shift_axis2(img_j)
        if (axis2 == 2_i32) sy_img = sy_img + shift_axis2(img_j)
        if (axis2 == 3_i32) sz_img = sz_img + shift_axis2(img_j)
        call accumulate_point_charge_potential(q, sx_img, sy_img, sz_img, tx, ty, tz, soft2, phi)
      end do
    end do
  end subroutine accumulate_point_charge_images_potential

  pure subroutine accumulate_point_charge_shifted_field( &
    q, sx, sy, sz, shift1, shift2, axis1, axis2, tx, ty, tz, soft2, ex, ey, ez &
    )
    real(dp), intent(in) :: q, sx, sy, sz, shift1, shift2, tx, ty, tz, soft2
    integer(i32), intent(in) :: axis1, axis2
    real(dp), intent(inout) :: ex, ey, ez
    real(dp) :: sx_img, sy_img, sz_img

    sx_img = sx
    sy_img = sy
    sz_img = sz
    if (axis1 == 1_i32) sx_img = sx_img + shift1
    if (axis1 == 2_i32) sy_img = sy_img + shift1
    if (axis1 == 3_i32) sz_img = sz_img + shift1
    if (axis2 == 1_i32) sx_img = sx_img + shift2
    if (axis2 == 2_i32) sy_img = sy_img + shift2
    if (axis2 == 3_i32) sz_img = sz_img + shift2
    call accumulate_point_charge_field(q, sx_img, sy_img, sz_img, tx, ty, tz, soft2, ex, ey, ez)
  end subroutine accumulate_point_charge_shifted_field

  pure subroutine accumulate_point_charge_shifted_potential( &
    q, sx, sy, sz, shift1, shift2, axis1, axis2, tx, ty, tz, soft2, phi &
    )
    real(dp), intent(in) :: q, sx, sy, sz, shift1, shift2, tx, ty, tz, soft2
    integer(i32), intent(in) :: axis1, axis2
    real(dp), intent(inout) :: phi
    real(dp) :: sx_img, sy_img, sz_img

    sx_img = sx
    sy_img = sy
    sz_img = sz
    if (axis1 == 1_i32) sx_img = sx_img + shift1
    if (axis1 == 2_i32) sy_img = sy_img + shift1
    if (axis1 == 3_i32) sz_img = sz_img + shift1
    if (axis2 == 1_i32) sx_img = sx_img + shift2
    if (axis2 == 2_i32) sy_img = sy_img + shift2
    if (axis2 == 3_i32) sz_img = sz_img + shift2
    call accumulate_point_charge_potential(q, sx_img, sy_img, sz_img, tx, ty, tz, soft2, phi)
  end subroutine accumulate_point_charge_shifted_potential

  !> 評価点を含む target leaf とその中心を返す。葉が無ければ leaf_node = 0。periodic2 の点は呼び出し側が
  !! wrap_periodic2_point で正準化済みで、展開と near 項も同じ座標を使うので、ここでは折り返さない。
  subroutine locate_target_leaf(plan, r_eval, leaf_node, leaf_center)
    type(fmm_plan_type), intent(in) :: plan
    real(dp), intent(in) :: r_eval(3)
    integer(i32), intent(out) :: leaf_node
    real(dp), intent(out) :: leaf_center(3)

    if (plan%target_tree_ready) then
      call descend_to_leaf( &
        plan%target_tree, check_root_extent=.true., r_eval=r_eval, leaf_node=leaf_node, leaf_center=leaf_center &
        )
    else
      call descend_to_leaf( &
        plan%source_tree, check_root_extent=.not. plan%options%use_periodic2, r_eval=r_eval, leaf_node=leaf_node, &
        leaf_center=leaf_center &
        )
      ! Source leaves bound the sources, not every point routed to their octant. M2L separation
      ! only guarantees the local expansion inside those bounds; use the direct path outside.
      if (leaf_node > 0_i32) then
        if (any(abs(r_eval - leaf_center) > plan%source_tree%node_half_size(:, leaf_node))) then
          leaf_node = 0_i32
          leaf_center = 0.0_dp
        end if
      end if
    end if
  end subroutine locate_target_leaf

  !> 木を根から評価点の八分木へ下りて葉を返す。check_root_extent なら根の箱の外の点で leaf_node = 0。
  !! 点の八分木に子が無ければ、中心が最も近い子へ進む。
  subroutine descend_to_leaf(tree, check_root_extent, r_eval, leaf_node, leaf_center)
    type(fmm_tree_type), intent(in) :: tree
    logical, intent(in) :: check_root_extent
    real(dp), intent(in) :: r_eval(3)
    integer(i32), intent(out) :: leaf_node
    real(dp), intent(out) :: leaf_center(3)
    integer(i32) :: oct, child_k, child, cand, axis
    real(dp) :: best_dist2, dist2, dx, dy, dz, extent_eps

    leaf_node = 0_i32
    leaf_center = 0.0_dp
    if (tree%nnode <= 0_i32) return

    if (check_root_extent) then
      extent_eps = 1.0d-12*max(1.0d0, maxval(abs(tree%node_center(:, 1_i32))))
      do axis = 1_i32, 3_i32
        if (abs(r_eval(axis) - tree%node_center(axis, 1_i32)) > tree%node_half_size(axis, 1_i32) + extent_eps) return
      end do
    end if

    leaf_node = 1_i32
    if (tree%complete_octants) then
      do while (tree%child_count(leaf_node) > 0_i32)
        oct = octant_index(r_eval(1), r_eval(2), r_eval(3), tree%node_center(:, leaf_node))
        leaf_node = tree%child_by_octant(oct, leaf_node)
      end do
      leaf_center = tree%node_center(:, leaf_node)
      return
    end if

    do while (tree%child_count(leaf_node) > 0_i32)
      oct = octant_index(r_eval(1), r_eval(2), r_eval(3), tree%node_center(:, leaf_node))
      child = tree%child_by_octant(oct, leaf_node)
      if (child <= 0_i32) then
        child = tree%child_idx(1_i32, leaf_node)
        best_dist2 = huge(1.0d0)
        do child_k = 1_i32, tree%child_count(leaf_node)
          cand = tree%child_idx(child_k, leaf_node)
          dx = r_eval(1) - tree%node_center(1, cand)
          dy = r_eval(2) - tree%node_center(2, cand)
          dz = r_eval(3) - tree%node_center(3, cand)
          dist2 = dx*dx + dy*dy + dz*dz
          if (dist2 < best_dist2) then
            best_dist2 = dist2
            child = cand
          end if
        end do
      end if
      leaf_node = child
    end do
    leaf_center = tree%node_center(:, leaf_node)
  end subroutine descend_to_leaf

end module bem_coulomb_fmm_eval_ops
