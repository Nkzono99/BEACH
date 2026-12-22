!> Coulomb FMM state 更新と upward/downward pass。
module bem_coulomb_fmm_state_ops
  use, intrinsic :: iso_c_binding, only: c_int
  use bem_kinds, only: dp, sp, i32, i64
  use bem_constants, only: eps0
  use bem_coulomb_fmm_types, only: fmm_plan_type, fmm_state_type, fmm_tree_type, initialize_fmm_state, reset_fmm_state, &
                                   m2l_lane_width, m2l_lane_width_sp
  use bem_periodic_zero_mode_plan, only: refresh_periodic_zero_mode_state
  use bem_periodic_shell_mean, only: refresh_periodic_shell_mean_state
  use bem_mpi, only: mpi_context, mpi_get_rank_size, mpi_allgatherv_inplace_real_dp, mpi_allgatherv_inplace_i32
  use bem_coulomb_fmm_m2l_order4, only: m2l_lane_step_order4, m2l_lane_step_order4_harmonic_sp, &
                                        m2l_fold_multipole_order4, m2l_unfold_local_order4, &
                                        m2l_group_order4_avx512, m2l_harmonic_ncoef, m2l_harmonic_coef
  implicit none
  private

  public :: core_update_state_impl
  public :: core_destroy_state_impl

contains

  !> ソース電荷から FMM state を更新する。
  !! @param[in] plan 構築済みの FMM 計画。
  !! @param[inout] state 更新対象の state。
  !! @param[in] src_q ソース電荷量。
  !! @param[in] mpi 与えると M2L の target node の group を rank で分担し、局所展開を allgather で揃える。
  subroutine core_update_state_impl(plan, state, src_q, mpi)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(inout) :: state
    real(dp), intent(in) :: src_q(:)
    type(mpi_context), intent(in), optional :: mpi
    integer(i32) :: n_target_nodes, source_idx, cell, rank, rank_count, block_begin, block_end, lanes, i
    integer(i32), allocatable :: block_counts(:), block_offsets(:), group_cost(:)
    real(dp) :: total_charge, e_bottom, phi_gauge, z_gauge, q_scale

    if (.not. plan%built) error stop 'FMM plan is not built.'
    if (size(src_q) /= plan%nsrc) error stop 'src_q size does not match plan.'

    state%ready = .false.
    call ensure_state_capacity(plan, state)
    q_scale = 0.0_dp
    if (plan%nsrc > 0_i32) q_scale = maxval(abs(src_q))
    state%near_q_scale = q_scale
    if (plan%panel_source .and. plan%options%near_field_single) then
      state%near_p0_scale = q_scale/plan%near_panels_sp%area_ref
    else
      state%near_p0_scale = 0.0_dp
    end if
    if (plan%periodic_k0_ready) then
      total_charge = sum(src_q)
      z_gauge = plan%periodic_k0_plan%break_z(1)
      e_bottom = -0.5_dp*total_charge/(eps0*plan%periodic_k0_plan%area_xy)
      phi_gauge = 0.0_dp
      do source_idx = 1_i32, plan%nsrc
        phi_gauge = phi_gauge - 0.5_dp*src_q(source_idx)* &
                    (sum(plan%periodic_k0_plan%panel(source_idx)%z)/3.0_dp - z_gauge)/ &
                    (eps0*plan%periodic_k0_plan%area_xy)
      end do
      call refresh_periodic_zero_mode_state( &
        plan%periodic_k0_plan, src_q, e_bottom, z_gauge, phi_gauge, state%periodic_k0_state &
        )
      call refresh_periodic_shell_mean_state(plan%periodic_shell_mean, src_q, state%periodic_shell_mean_state)
    end if
    if (plan%periodic_operator%ready) then
      if (allocated(state%periodic_multipole)) then
        if (any(shape(state%periodic_multipole) /= [plan%ncoef, plan%periodic_operator%root_source_count])) then
          deallocate (state%periodic_multipole)
        end if
      end if
      if (.not. allocated(state%periodic_multipole)) then
        allocate (state%periodic_multipole(plan%ncoef, plan%periodic_operator%root_source_count))
      end if
      state%periodic_multipole = 0.0_dp
      do source_idx = 1_i32, plan%nsrc
        cell = plan%periodic_operator%source_cell(source_idx)
        state%periodic_multipole(:, cell) = state%periodic_multipole(:, cell) + &
                                            src_q(source_idx)*plan%periodic_operator%source_p2m_basis(:, source_idx)
      end do
      if (allocated(state%anchor_local)) then
        if (any(shape(state%anchor_local) /= [plan%ncoef, plan%periodic_operator%anchor_count])) then
          deallocate (state%anchor_local, state%anchor_local_active)
        end if
      end if
      if (.not. allocated(state%anchor_local)) then
        allocate (state%anchor_local(plan%ncoef, plan%periodic_operator%anchor_count), &
                  state%anchor_local_active(plan%periodic_operator%anchor_count))
      end if
      state%anchor_local = 0.0_dp
      state%anchor_local_active = 0_i32
    end if
    n_target_nodes = merge(plan%target_tree%nnode, plan%source_tree%nnode, plan%target_tree_ready)
    lanes = plan%m2l_lanes
    rank = 0_i32
    rank_count = 1_i32
    if (present(mpi)) call mpi_get_rank_size(rank, rank_count, mpi)

    if (rank_count <= 1_i32) then
      ! Single-rank fast path: fuse all passes into a single OpenMP parallel region and write M2L directly to state%local.
      !$omp parallel default(none) shared(plan, state, src_q, n_target_nodes) private(i)
      if (associated(state%multipole_active)) then
        !$omp do schedule(static)
        do i = 1_i32, size(state%multipole_active)
          state%multipole_active(i) = 0_i32
        end do
        !$omp end do nowait
      end if
      if (associated(state%local_active)) then
        !$omp do schedule(static)
        do i = 1_i32, size(state%local_active)
          state%local_active(i) = 0_i32
        end do
        !$omp end do nowait
      end if
      if (plan%nsrc > 0_i32) then
        !$omp do schedule(static)
        do i = 1_i32, plan%nsrc
          state%src_q(i) = src_q(i)
        end do
        !$omp end do
      end if
      if (plan%nsource_leaf <= 0_i32 .and. associated(state%multipole)) then
        !$omp single
        state%multipole = 0.0d0
        !$omp end single
      end if
      if (plan%m2l_pair_count <= 0_i32 .and. associated(state%local)) then
        !$omp single
        state%local = 0.0d0
        !$omp end single
      end if

      call p2m_leaf_moments(plan, state)
      call m2m_upward_pass(plan, state)
      if (plan%m2l_pair_count > 0_i32) then
        call prepare_signed_multipoles(plan, state)
        if (plan%m2l_single) then
          call m2l_accumulate_sp(plan, state, 1_i32, plan%m2l_group_count, .true.)
        else
          call m2l_accumulate_dp(plan, state, 1_i32, plan%m2l_group_count, .true.)
        end if
      end if
      if (n_target_nodes > 0_i32) then
        call apply_periodic_target_correction(plan, state)
        if (plan%target_tree_ready) then
          call l2l_downward_pass(plan, plan%target_tree, state)
        else
          call l2l_downward_pass(plan, plan%source_tree, state)
        end if
        call finalize_leaf_local_expansions(plan, state)
      end if
      call refresh_near_field_strengths(plan, state)
      !$omp end parallel
    else
      allocate (block_counts(rank_count), block_offsets(rank_count), group_cost(plan%m2l_group_count))
      group_cost = 0_i32
      !$omp parallel default(none) &
      !$omp shared(plan, state, src_q, rank, rank_count, block_begin, block_end) &
      !$omp shared(block_counts, block_offsets, group_cost) private(i)
      if (associated(state%multipole_active)) then
        !$omp do schedule(static)
        do i = 1_i32, size(state%multipole_active)
          state%multipole_active(i) = 0_i32
        end do
        !$omp end do nowait
      end if
      if (associated(state%local_active)) then
        !$omp do schedule(static)
        do i = 1_i32, size(state%local_active)
          state%local_active(i) = 0_i32
        end do
        !$omp end do nowait
      end if
      if (plan%nsrc > 0_i32) then
        !$omp do schedule(static)
        do i = 1_i32, plan%nsrc
          state%src_q(i) = src_q(i)
        end do
        !$omp end do
      end if
      if (plan%nsource_leaf <= 0_i32 .and. associated(state%multipole)) then
        !$omp single
        state%multipole = 0.0d0
        !$omp end single
      end if
      if (plan%m2l_pair_count <= 0_i32 .and. associated(state%local)) then
        !$omp single
        state%local = 0.0d0
        !$omp end single
      end if

      call p2m_leaf_moments(plan, state)
      call m2m_upward_pass(plan, state)
      if (plan%m2l_pair_count > 0_i32) then
        call prepare_signed_multipoles(plan, state)
        call count_active_m2l_steps(plan, state, group_cost)
      end if
      !$omp single
      call m2l_rank_blocks(group_cost, rank_count, block_counts, block_offsets)
      block_begin = block_offsets(rank + 1_i32) + 1_i32
      block_end = block_offsets(rank + 1_i32) + block_counts(rank + 1_i32)
      !$omp end single
      if (plan%m2l_pair_count > 0_i32) then
        if (plan%m2l_single) then
          call m2l_accumulate_sp(plan, state, block_begin, block_end, .false.)
        else
          call m2l_accumulate_dp(plan, state, block_begin, block_end, .false.)
        end if
      end if
      !$omp end parallel

      if (plan%m2l_pair_count > 0_i32) then
        call mpi_allgatherv_inplace_real_dp( &
          mpi, state%m2l_slot_local, block_counts*lanes*plan%ncoef, block_offsets*lanes*plan%ncoef &
          )
        call mpi_allgatherv_inplace_i32( &
          mpi, state%m2l_slot_active, block_counts*lanes, block_offsets*lanes &
          )
      end if

      !$omp parallel default(none) shared(plan, state, n_target_nodes)
      if (plan%m2l_pair_count > 0_i32) call scatter_m2l_slots(plan, state)
      if (n_target_nodes > 0_i32) then
        call apply_periodic_target_correction(plan, state)
        if (plan%target_tree_ready) then
          call l2l_downward_pass(plan, plan%target_tree, state)
        else
          call l2l_downward_pass(plan, plan%source_tree, state)
        end if
        call finalize_leaf_local_expansions(plan, state)
      end if
      call refresh_near_field_strengths(plan, state)
      !$omp end parallel
    end if

    state%ready = .true.
    state%update_count = state%update_count + 1_i32
  end subroutine core_update_state_impl

  !> FMM state に確保した資源を解放する。
  !! @param[inout] state 解放対象の state。
  subroutine core_destroy_state_impl(state)
    type(fmm_state_type), intent(inout) :: state

    call reset_fmm_state(state)
  end subroutine core_destroy_state_impl

  subroutine ensure_state_capacity(plan, state)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(inout) :: state
    integer(i32) :: n_target_nodes, nslot

    n_target_nodes = plan%source_tree%nnode
    if (plan%target_tree_ready) n_target_nodes = plan%target_tree%nnode
    nslot = max(1_i32, plan%m2l_lanes*plan%m2l_group_count)

    if (state%update_count <= 0_i32) then
      call initialize_fmm_state(state)
      if (associated(state%src_q)) deallocate (state%src_q)
      if (associated(state%multipole)) deallocate (state%multipole)
      if (associated(state%multipole_active)) deallocate (state%multipole_active)
      if (associated(state%local)) deallocate (state%local)
      if (associated(state%local_active)) deallocate (state%local_active)
      allocate (state%src_q(plan%nsrc))
      allocate (state%multipole(plan%ncoef, max(1_i32, plan%source_tree%nnode)))
      allocate (state%multipole_active(max(1_i32, plan%source_tree%nnode)))
      allocate (state%local(plan%ncoef, max(1_i32, n_target_nodes)))
      allocate (state%local_active(max(1_i32, n_target_nodes)))
      allocate (state%m2l_slot_local(plan%ncoef, nslot))
      allocate (state%m2l_slot_active(nslot))
      call ensure_aux_state_capacity(plan, state)
      return
    end if

    if (associated(state%src_q)) then
      if (size(state%src_q) /= plan%nsrc) deallocate (state%src_q)
    end if
    if (.not. associated(state%src_q)) allocate (state%src_q(plan%nsrc))

    if (associated(state%multipole)) then
      if (size(state%multipole, 1) /= plan%ncoef .or. size(state%multipole, 2) /= max(1_i32, plan%source_tree%nnode)) then
        deallocate (state%multipole)
      end if
    end if
    if (.not. associated(state%multipole)) allocate (state%multipole(plan%ncoef, max(1_i32, plan%source_tree%nnode)))
    if (associated(state%multipole_active)) then
      if (size(state%multipole_active) /= max(1_i32, plan%source_tree%nnode)) deallocate (state%multipole_active)
    end if
    if (.not. associated(state%multipole_active)) allocate (state%multipole_active(max(1_i32, plan%source_tree%nnode)))

    if (associated(state%local)) then
      if (size(state%local, 1) /= plan%ncoef .or. size(state%local, 2) /= max(1_i32, n_target_nodes)) then
        deallocate (state%local)
      end if
    end if
    if (.not. associated(state%local)) allocate (state%local(plan%ncoef, max(1_i32, n_target_nodes)))
    if (associated(state%local_active)) then
      if (size(state%local_active) /= max(1_i32, n_target_nodes)) deallocate (state%local_active)
    end if
    if (.not. associated(state%local_active)) allocate (state%local_active(max(1_i32, n_target_nodes)))

    if (allocated(state%m2l_slot_local)) then
      if (size(state%m2l_slot_local, 1) /= plan%ncoef .or. size(state%m2l_slot_local, 2) /= nslot) then
        deallocate (state%m2l_slot_local, state%m2l_slot_active)
      end if
    end if
    if (.not. allocated(state%m2l_slot_local)) then
      allocate (state%m2l_slot_local(plan%ncoef, nslot))
      allocate (state%m2l_slot_active(nslot))
    end if
    call ensure_aux_state_capacity(plan, state)
  end subroutine ensure_state_capacity

  subroutine ensure_aux_state_capacity(plan, state)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(inout) :: state
    integer(i32) :: nleaf, n_p0, n_pt, n_dp, nsnode, nanchor

    nleaf = max(1_i32, plan%nleaf)
    nsnode = max(1_i32, plan%source_tree%nnode)
    if (allocated(state%leaf_local_active)) then
      if (size(state%leaf_local_active) /= nleaf) deallocate (state%leaf_local_active)
    end if
    if (.not. allocated(state%leaf_local_active)) allocate (state%leaf_local_active(nleaf))
    if (allocated(state%near_leaf_active)) then
      if (size(state%near_leaf_active) /= nleaf) deallocate (state%near_leaf_active)
    end if
    if (.not. allocated(state%near_leaf_active)) allocate (state%near_leaf_active(nleaf))

    if (plan%m2l_single) then
      if (allocated(state%signed_multipole_sp)) then
        if (size(state%signed_multipole_sp, 2) /= nsnode) deallocate (state%signed_multipole_sp)
      end if
      if (.not. allocated(state%signed_multipole_sp)) allocate (state%signed_multipole_sp(m2l_harmonic_ncoef, nsnode))
    else
      if (allocated(state%signed_multipole_dp)) then
        if (size(state%signed_multipole_dp, 1) /= plan%ncoef .or. size(state%signed_multipole_dp, 2) /= nsnode) then
          deallocate (state%signed_multipole_dp)
        end if
      end if
      if (.not. allocated(state%signed_multipole_dp)) allocate (state%signed_multipole_dp(plan%ncoef, nsnode))
    end if

    if (plan%options%order == 4_i32 .and. plan%ncoef == 35_i32 .and. plan%eval_term_count == 20_i32) then
      if (allocated(state%leaf_e_coeff)) then
        if (size(state%leaf_e_coeff, 3) /= nleaf) deallocate (state%leaf_e_coeff, state%leaf_phi_coeff)
      end if
      if (.not. allocated(state%leaf_e_coeff)) then
        allocate (state%leaf_e_coeff(20, 3, nleaf), state%leaf_phi_coeff(35, nleaf))
      end if
      if (plan%periodic_operator%ready .and. plan%periodic_operator%anchor_count > 0_i32) then
        nanchor = plan%periodic_operator%anchor_count
        if (allocated(state%anchor_e_coeff)) then
          if (size(state%anchor_e_coeff, 3) /= nanchor) deallocate (state%anchor_e_coeff, state%anchor_phi_coeff)
        end if
        if (.not. allocated(state%anchor_e_coeff)) then
          allocate (state%anchor_e_coeff(20, 3, nanchor), state%anchor_phi_coeff(35, nanchor))
        end if
      end if
    end if

    if (plan%panel_source .and. plan%options%near_field_single) then
      if (allocated(state%near_q_sp)) then
        if (size(state%near_q_sp) /= plan%nsrc) deallocate (state%near_q_sp)
      end if
      if (.not. allocated(state%near_q_sp)) allocate (state%near_q_sp(plan%nsrc))
      n_p0 = 1_i32
      n_pt = 1_i32
      if (allocated(plan%near_panels_sp%p0_src_idx)) n_p0 = max(1_i32, int(size(plan%near_panels_sp%p0_src_idx), i32))
      if (allocated(plan%near_panels_sp%pt_src_idx)) n_pt = max(1_i32, int(size(plan%near_panels_sp%pt_src_idx), i32))
      if (allocated(state%near_p0_sigma)) then
        if (size(state%near_p0_sigma) /= n_p0) deallocate (state%near_p0_sigma)
      end if
      if (.not. allocated(state%near_p0_sigma)) allocate (state%near_p0_sigma(n_p0))
      if (allocated(state%near_pt_q)) then
        if (size(state%near_pt_q) /= n_pt) deallocate (state%near_pt_q)
      end if
      if (.not. allocated(state%near_pt_q)) allocate (state%near_pt_q(n_pt))
    else if (plan%panel_source) then
      n_dp = 1_i32
      if (allocated(plan%near_source_idx)) n_dp = max(1_i32, int(size(plan%near_source_idx), i32))
      if (allocated(state%near_dp_sigma)) then
        if (size(state%near_dp_sigma) /= n_dp) deallocate (state%near_dp_sigma)
      end if
      if (.not. allocated(state%near_dp_sigma)) allocate (state%near_dp_sigma(n_dp))
    end if
  end subroutine ensure_aux_state_capacity

  subroutine p2m_leaf_moments(plan, state)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(inout) :: state
    integer(i32) :: leaf_idx, node_idx, p, idx, p_end, alpha_idx
    real(dp) :: leaf_multipole(plan%ncoef)
    logical :: leaf_active

    if (plan%nsource_leaf <= 0_i32) return
    !$omp do schedule(static)
    do leaf_idx = 1_i32, plan%nsource_leaf
      node_idx = plan%source_leaf_nodes(leaf_idx)
      leaf_multipole = 0.0d0
      leaf_active = .false.
      p_end = plan%source_tree%node_start(node_idx) + plan%source_tree%node_count(node_idx) - 1_i32
      do p = plan%source_tree%node_start(node_idx), p_end
        idx = plan%source_tree%elem_order(p)
        if (abs(state%src_q(idx)) <= tiny(1.0d0)) cycle
        do alpha_idx = 1_i32, plan%ncoef
          leaf_multipole(alpha_idx) = leaf_multipole(alpha_idx) + state%src_q(idx)*plan%source_p2m_basis(alpha_idx, p)
        end do
      end do
      leaf_active = coefficient_vector_is_active(leaf_multipole)
      state%multipole(:, node_idx) = leaf_multipole
      state%multipole_active(node_idx) = merge(1_i32, 0_i32, leaf_active)
    end do
    !$omp end do
  end subroutine p2m_leaf_moments

  subroutine m2m_upward_pass(plan, state)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(inout) :: state
    integer(i32) :: depth, level_pos, level_start_pos, level_end_pos
    integer(i32) :: node_idx, child_k, child_node, beta_idx, term_idx, alpha_idx, delta_idx
    real(dp) :: node_multipole(plan%ncoef)
    logical :: node_active

    if (plan%source_tree%max_depth <= 0_i32) return
    do depth = plan%source_tree%max_depth - 1_i32, 0_i32, -1_i32
      level_start_pos = plan%source_tree%level_start(depth + 1_i32)
      level_end_pos = plan%source_tree%level_start(depth + 2_i32) - 1_i32
      !$omp do schedule(static)
      do level_pos = level_start_pos, level_end_pos
        node_idx = plan%source_tree%level_nodes(level_pos)
        if (plan%source_tree%child_count(node_idx) <= 0_i32) cycle
        node_multipole = 0.0d0
        do child_k = 1_i32, plan%source_tree%child_count(node_idx)
          child_node = plan%source_tree%child_idx(child_k, node_idx)
          if (state%multipole_active(child_node) == 0_i32) cycle
          do beta_idx = 1_i32, plan%ncoef
            do term_idx = 1_i32, plan%m2m_term_count(beta_idx)
              alpha_idx = plan%m2m_alpha_list(term_idx, beta_idx)
              delta_idx = plan%m2m_delta_list(term_idx, beta_idx)
              node_multipole(beta_idx) = node_multipole(beta_idx) &
                                         + state%multipole(alpha_idx, child_node) &
                                         *plan%source_shift_monomial(delta_idx, child_node)
            end do
          end do
        end do
        node_active = coefficient_vector_is_active(node_multipole)
        state%multipole(:, node_idx) = node_multipole
        state%multipole_active(node_idx) = merge(1_i32, 0_i32, node_active)
      end do
      !$omp end do
    end do
  end subroutine m2m_upward_pass

  !> Precompute signed source multipoles once per active source node. The SP M2L takes them normalized to be
  !! dimensionless and folded to the coefficients of the harmonic kernel.
  subroutine prepare_signed_multipoles(plan, state)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(inout) :: state
    integer(i32) :: s_node, beta_idx
    real(dp) :: inv_q_scale, val, folded(35)

    if (plan%source_tree%nnode <= 0_i32) return
    if (plan%m2l_single) then
      inv_q_scale = 0.0_dp
      if (state%near_q_scale > tiny(1.0_dp)) inv_q_scale = 1.0_dp/state%near_q_scale
      !$omp do schedule(static)
      do s_node = 1_i32, plan%source_tree%nnode
        if (state%multipole_active(s_node) == 0_i32) then
          state%signed_multipole_sp(:, s_node) = 0.0_sp
          cycle
        end if
        folded = state%multipole(1:35, s_node)*plan%m2l_mul_scale(1:35)*inv_q_scale
        call m2l_fold_multipole_order4(folded)
        do beta_idx = 1_i32, m2l_harmonic_ncoef
          val = folded(m2l_harmonic_coef(beta_idx))
          if (abs(val) <= tiny(1.0_dp)) then
            state%signed_multipole_sp(beta_idx, s_node) = 0.0_sp
          else
            state%signed_multipole_sp(beta_idx, s_node) = real(val, sp)
          end if
        end do
      end do
      !$omp end do
    else
      !$omp do schedule(static)
      do s_node = 1_i32, plan%source_tree%nnode
        if (state%multipole_active(s_node) == 0_i32) then
          state%signed_multipole_dp(:, s_node) = 0.0_dp
          cycle
        end if
        do beta_idx = 1_i32, plan%ncoef
          val = plan%alpha_sign(beta_idx)*state%multipole(beta_idx, s_node)
          if (abs(val) <= tiny(1.0_dp)) val = 0.0_dp
          state%signed_multipole_dp(beta_idx, s_node) = val
        end do
      end do
      !$omp end do
    end if
  end subroutine prepare_signed_multipoles

  !> group ごとに、どれかの lane の source の multipole が有効な step の数を数える。M2L の手間はこの数に
  !! 比例する（全 lane が無効な step は飛ばす）。
  subroutine count_active_m2l_steps(plan, state, group_cost)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(in) :: state
    integer(i32), intent(out) :: group_cost(:)
    integer(i32) :: group, step, lane, s_node, active_steps, lanes

    lanes = plan%m2l_lanes
    ! group は step の多い順に並ぶので、静的に分けると先頭の thread に偏る。
    !$omp do schedule(dynamic, 8)
    do group = 1_i32, plan%m2l_group_count
      active_steps = 0_i32
      do step = plan%m2l_group_start(group), plan%m2l_group_start(group + 1_i32) - 1_i32
        do lane = 1_i32, lanes
          s_node = plan%m2l_step_source(lane, step)
          if (s_node <= 0_i32) cycle
          if (state%multipole_active(s_node) == 0_i32) cycle
          active_steps = active_steps + 1_i32
          exit
        end do
      end do
      group_cost(group) = active_steps
    end do
    !$omp end do
  end subroutine count_active_m2l_steps

  !> M2L の group を rank 数で分け、各 rank の group 数と先頭 offset を返す。`group_cost` の和がほぼ
  !! 等しくなる連続ブロックにする。rank が 1 つのとき `group_cost` は読まない。手間がなければ全 group を rank 0 に置く。
  subroutine m2l_rank_blocks(group_cost, rank_count, block_counts, block_offsets)
    integer(i32), intent(in) :: group_cost(:)
    integer(i32), intent(in) :: rank_count
    integer(i32), intent(out) :: block_counts(:), block_offsets(:)
    integer(i32) :: group, owner
    integer(i64) :: cost_total, cost_before

    block_counts = 0_i32
    block_offsets = 0_i32
    if (rank_count <= 1_i32) then
      block_counts(1) = size(group_cost, kind=i32)
      return
    end if
    cost_total = sum(int(group_cost, i64))
    cost_before = 0_i64
    do group = 1_i32, size(group_cost, kind=i32)
      owner = 0_i32
      if (cost_total > 0_i64) then
        owner = int(min(int(rank_count - 1_i32, i64), (cost_before*int(rank_count, i64))/cost_total), i32)
      end if
      block_counts(owner + 1_i32) = block_counts(owner + 1_i32) + 1_i32
      cost_before = cost_before + int(group_cost(group), i64)
    end do
    do owner = 2_i32, rank_count
      block_offsets(owner) = block_offsets(owner - 1_i32) + block_counts(owner - 1_i32)
    end do
  end subroutine m2l_rank_blocks

  !> 8-lane single-precision order-4 M2L accumulation using dimensionless rescaled multipoles/derivatives.
  subroutine m2l_accumulate_sp(plan, state, g_begin, g_end, direct_scatter)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(inout) :: state
    integer(i32), intent(in) :: g_begin, g_end
    logical, intent(in) :: direct_scatter
    integer(i32) :: group, lane, t_node, slot
    real(sp) :: local_acc(m2l_lane_width_sp, m2l_harmonic_ncoef)
    real(dp) :: loc_scale_q(m2l_harmonic_ncoef), local_dp(35)

    if (plan%m2l_pair_count <= 0_i32) return
    loc_scale_q = state%near_q_scale*plan%m2l_loc_scale(m2l_harmonic_coef)
    !$omp do schedule(dynamic, 1)
    do group = g_begin, g_end
      call accumulate_m2l_group_sp(plan, state, plan%m2l_group_start(group), plan%m2l_group_start(group + 1_i32) - 1_i32, local_acc)
      do lane = 1_i32, m2l_lane_width_sp
        if (direct_scatter) then
          t_node = plan%m2l_group_target(lane, group)
          if (t_node <= 0_i32) cycle
          local_dp(m2l_harmonic_coef) = real(local_acc(lane, :), dp)*loc_scale_q
          call m2l_unfold_local_order4(local_dp)
          state%local(1:35, t_node) = local_dp
          state%local_active(t_node) = merge(1_i32, 0_i32, coefficient_vector_is_active(local_dp))
        else
          slot = (group - 1_i32)*m2l_lane_width_sp + lane
          local_dp(m2l_harmonic_coef) = real(local_acc(lane, :), dp)*loc_scale_q
          call m2l_unfold_local_order4(local_dp)
          state%m2l_slot_local(1:35, slot) = local_dp
          state%m2l_slot_active(slot) = merge(1_i32, 0_i32, coefficient_vector_is_active(local_dp))
        end if
      end do
    end do
    !$omp end do
  end subroutine m2l_accumulate_sp

  !> step_begin から step_end までの M2L の寄与の和（無次元）を local_acc に返す。
  subroutine accumulate_m2l_group_sp(plan, state, step_begin, step_end, local_acc)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(in) :: state
    integer(i32), intent(in) :: step_begin, step_end
    real(sp), intent(out) :: local_acc(m2l_lane_width_sp, m2l_harmonic_ncoef)
    real(sp) :: source_coeff(m2l_lane_width_sp, m2l_harmonic_ncoef)
    integer(i32) :: step, lane, s_node
    logical :: step_active

    local_acc = 0.0_sp
    if (step_end < step_begin) return
    if (m2l_group_order4_avx512( &
        step_end - step_begin + 1_i32, plan%m2l_step_source(1, step_begin), state%signed_multipole_sp, &
        state%multipole_active, plan%m2l_deriv_sp(1, 1, step_begin), local_acc &
        ) /= 0_c_int) return
    do step = step_begin, step_end
      step_active = .false.
      do lane = 1_i32, m2l_lane_width_sp
        s_node = plan%m2l_step_source(lane, step)
        if (s_node > 0_i32) then
          if (state%multipole_active(s_node) /= 0_i32) then
            step_active = .true.
            exit
          end if
        end if
      end do
      if (.not. step_active) cycle
      do lane = 1_i32, m2l_lane_width_sp
        s_node = plan%m2l_step_source(lane, step)
        if (s_node > 0_i32) then
          if (state%multipole_active(s_node) /= 0_i32) then
            source_coeff(lane, :) = state%signed_multipole_sp(:, s_node)
          else
            source_coeff(lane, :) = 0.0_sp
          end if
        else
          source_coeff(lane, :) = 0.0_sp
        end if
      end do
      call m2l_lane_step_order4_harmonic_sp(source_coeff, plan%m2l_deriv_sp(:, :, step), local_acc)
    end do
  end subroutine accumulate_m2l_group_sp

  !> 4-lane double-precision M2L accumulation (order 4 uses generated kernel; general order uses index table).
  subroutine m2l_accumulate_dp(plan, state, g_begin, g_end, direct_scatter)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(inout) :: state
    integer(i32), intent(in) :: g_begin, g_end
    logical, intent(in) :: direct_scatter
    integer(i32) :: group, step, lane, s_node, t_node, alpha_idx, beta_idx, slot
    real(dp) :: local_acc(m2l_lane_width, plan%ncoef), source_coeff(m2l_lane_width, plan%ncoef)
    logical :: step_active

    if (plan%m2l_pair_count <= 0_i32) return
    !$omp do schedule(dynamic, 1)
    do group = g_begin, g_end
      local_acc = 0.0d0
      do step = plan%m2l_group_start(group), plan%m2l_group_start(group + 1_i32) - 1_i32
        step_active = .false.
        do lane = 1_i32, m2l_lane_width
          s_node = plan%m2l_step_source(lane, step)
          if (s_node > 0_i32) then
            if (state%multipole_active(s_node) /= 0_i32) then
              step_active = .true.
              exit
            end if
          end if
        end do
        if (.not. step_active) cycle
        do lane = 1_i32, m2l_lane_width
          s_node = plan%m2l_step_source(lane, step)
          if (s_node > 0_i32) then
            if (state%multipole_active(s_node) /= 0_i32) then
              source_coeff(lane, :) = state%signed_multipole_dp(:, s_node)
            else
              source_coeff(lane, :) = 0.0d0
            end if
          else
            source_coeff(lane, :) = 0.0d0
          end if
        end do
        if (plan%ncoef == 35_i32 .and. m2l_lane_width == 4_i32) then
          call m2l_lane_step_order4(source_coeff, plan%m2l_deriv(:, :, step), local_acc)
          cycle
        end if
        do beta_idx = 1_i32, plan%ncoef
          do alpha_idx = 1_i32, plan%ncoef
            local_acc(:, alpha_idx) = local_acc(:, alpha_idx) + source_coeff(:, beta_idx)* &
                                      plan%m2l_deriv(:, plan%alpha_beta_deriv_idx(alpha_idx, beta_idx), step)
          end do
        end do
      end do
      do lane = 1_i32, m2l_lane_width
        if (direct_scatter) then
          t_node = plan%m2l_group_target(lane, group)
          if (t_node <= 0_i32) cycle
          state%local(:, t_node) = local_acc(lane, :)
          state%local_active(t_node) = merge(1_i32, 0_i32, coefficient_vector_is_active(local_acc(lane, :)))
        else
          slot = (group - 1_i32)*m2l_lane_width + lane
          state%m2l_slot_local(:, slot) = local_acc(lane, :)
          state%m2l_slot_active(slot) = merge(1_i32, 0_i32, coefficient_vector_is_active(local_acc(lane, :)))
        end if
      end do
    end do
    !$omp end do
  end subroutine m2l_accumulate_dp

  !> group の lane 順に並んだ M2L の結果を target node の局所展開へ移す（MPI 並列時）。
  subroutine scatter_m2l_slots(plan, state)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(inout) :: state
    integer(i32) :: group, lane, t_node, slot, lanes

    lanes = plan%m2l_lanes
    !$omp do schedule(static)
    do group = 1_i32, plan%m2l_group_count
      do lane = 1_i32, lanes
        t_node = plan%m2l_group_target(lane, group)
        if (t_node <= 0_i32) cycle
        slot = (group - 1_i32)*lanes + lane
        state%local(:, t_node) = state%m2l_slot_local(:, slot)
        state%local_active(t_node) = state%m2l_slot_active(slot)
      end do
    end do
    !$omp end do
  end subroutine scatter_m2l_slots

  !> 遠方補正を anchor 格子の局所展開として集計し、order 4 用の評価係数も事前パックする。
  subroutine apply_periodic_target_correction(plan, state)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(inout) :: state
    integer(i32) :: target_idx, source_idx, slot, anchor_count, built_count, term_idx, alpha_idx
    real(dp) :: node_local(plan%ncoef)
    logical :: node_active, pack_order4

    if (.not. plan%periodic_operator%ready) return
    if (.not. allocated(state%anchor_local)) return
    anchor_count = plan%periodic_operator%anchor_count
    built_count = plan%periodic_operator%built_count
    if (anchor_count <= 0_i32 .or. built_count <= 0_i32) return
    pack_order4 = (plan%options%order == 4_i32 .and. plan%ncoef == 35_i32 .and. plan%eval_term_count == 20_i32 &
                   .and. allocated(state%anchor_e_coeff))
    ! Iterate only over built_count active source cells instead of empty cells.
    !$omp do schedule(static)
    do target_idx = 1_i32, anchor_count
      node_local = 0.0_dp
      do slot = 1_i32, built_count
        source_idx = plan%periodic_operator%cells(slot)
        if (.not. coefficient_vector_is_active(state%periodic_multipole(:, source_idx))) cycle
        node_local = node_local + matmul(plan%periodic_operator%root_operator(:, :, (slot - 1_i32)*anchor_count + target_idx), &
                                         state%periodic_multipole(:, source_idx))
      end do
      node_active = coefficient_vector_is_active(node_local)
      state%anchor_local(:, target_idx) = node_local
      state%anchor_local_active(target_idx) = merge(1_i32, 0_i32, node_active)
      if (pack_order4) then
        if (node_active) then
          do term_idx = 1_i32, 20_i32
            state%anchor_e_coeff(term_idx, 1, target_idx) = -node_local(plan%eval_deriv_idx(1, term_idx))* &
                                                            plan%eval_inv_factorial(term_idx)
            state%anchor_e_coeff(term_idx, 2, target_idx) = -node_local(plan%eval_deriv_idx(2, term_idx))* &
                                                            plan%eval_inv_factorial(term_idx)
            state%anchor_e_coeff(term_idx, 3, target_idx) = -node_local(plan%eval_deriv_idx(3, term_idx))* &
                                                            plan%eval_inv_factorial(term_idx)
          end do
          do alpha_idx = 1_i32, 35_i32
            state%anchor_phi_coeff(alpha_idx, target_idx) = node_local(alpha_idx)/plan%alpha_factorial(alpha_idx)
          end do
        else
          state%anchor_e_coeff(:, :, target_idx) = 0.0_dp
          state%anchor_phi_coeff(:, target_idx) = 0.0_dp
        end if
      end if
    end do
    !$omp end do
  end subroutine apply_periodic_target_correction

  !> Fold contained periodic anchor_local expansions into leaf local expansions once per batch, and
  !! pre-pack scaled order-4 leaf gradient/potential coefficients for zero-indirection evaluation.
  subroutine finalize_leaf_local_expansions(plan, state)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(inout) :: state
    integer(i32) :: leaf_idx, leaf_node, anchor, alpha_idx, term_idx, gamma_idx, delta_idx
    real(dp) :: leaf_local(plan%ncoef)
    logical :: active, fold_anchor, has_anchor_local, pack_order4

    if (plan%nleaf <= 0_i32) return
    has_anchor_local = plan%periodic_operator%ready .and. allocated(state%anchor_local) .and. allocated(plan%leaf_anchor)
    pack_order4 = (plan%options%order == 4_i32 .and. plan%ncoef == 35_i32 .and. plan%eval_term_count == 20_i32 &
                   .and. allocated(state%leaf_e_coeff))

    !$omp do schedule(static)
    do leaf_idx = 1_i32, plan%nleaf
      leaf_node = plan%leaf_nodes(leaf_idx)
      active = state%local_active(leaf_node) /= 0_i32
      if (active) then
        leaf_local = state%local(:, leaf_node)
      else
        leaf_local = 0.0_dp
      end if
      fold_anchor = .false.
      if (has_anchor_local) then
        anchor = plan%leaf_anchor(leaf_idx)
        if (anchor > 0_i32) then
          if (state%anchor_local_active(anchor) /= 0_i32) fold_anchor = .true.
        end if
      end if
      if (fold_anchor) then
        do alpha_idx = 1_i32, plan%ncoef
          do term_idx = 1_i32, plan%l2l_term_count(alpha_idx)
            gamma_idx = plan%l2l_gamma_list(term_idx, alpha_idx)
            delta_idx = plan%l2l_delta_list(term_idx, alpha_idx)
            leaf_local(alpha_idx) = leaf_local(alpha_idx) + state%anchor_local(gamma_idx, anchor) &
                                    *plan%leaf_anchor_shift(delta_idx, leaf_idx)
          end do
        end do
        active = coefficient_vector_is_active(leaf_local)
        state%local(:, leaf_node) = leaf_local
        state%local_active(leaf_node) = merge(1_i32, 0_i32, active)
      end if
      state%leaf_local_active(leaf_idx) = merge(1_i32, 0_i32, active)
      if (pack_order4) then
        if (active) then
          do term_idx = 1_i32, 20_i32
            state%leaf_e_coeff(term_idx, 1, leaf_idx) = -leaf_local(plan%eval_deriv_idx(1, term_idx))* &
                                                        plan%eval_inv_factorial(term_idx)
            state%leaf_e_coeff(term_idx, 2, leaf_idx) = -leaf_local(plan%eval_deriv_idx(2, term_idx))* &
                                                        plan%eval_inv_factorial(term_idx)
            state%leaf_e_coeff(term_idx, 3, leaf_idx) = -leaf_local(plan%eval_deriv_idx(3, term_idx))* &
                                                        plan%eval_inv_factorial(term_idx)
          end do
          do alpha_idx = 1_i32, 35_i32
            state%leaf_phi_coeff(alpha_idx, leaf_idx) = leaf_local(alpha_idx)/plan%alpha_factorial(alpha_idx)
          end do
        else
          state%leaf_e_coeff(:, :, leaf_idx) = 0.0_dp
          state%leaf_phi_coeff(:, leaf_idx) = 0.0_dp
        end if
      end if
    end do
    !$omp end do
  end subroutine finalize_leaf_local_expansions

  !> Refresh per-batch normalized near-field panel strengths once per update_state instead of per particle step.
  subroutine refresh_near_field_strengths(plan, state)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_state_type), intent(inout) :: state
    integer(i32) :: leaf_idx, m, idx, b0, e0
    real(dp) :: q_scale, inv_q_scale, qv
    real(sp) :: q_max
    logical :: active

    if (plan%nleaf <= 0_i32) return
    q_scale = state%near_q_scale
    if (q_scale <= tiny(1.0_dp)) then
      !$omp do schedule(static)
      do leaf_idx = 1_i32, plan%nleaf
        state%near_leaf_active(leaf_idx) = 0_i32
      end do
      !$omp end do
      return
    end if
    inv_q_scale = 1.0_dp/q_scale

    if (plan%panel_source .and. plan%options%near_field_single) then
      !$omp do schedule(static)
      do idx = 1_i32, plan%nsrc
        qv = state%src_q(idx)
        state%near_q_sp(idx) = merge(real(qv*inv_q_scale, sp), 0.0_sp, abs(qv) > tiny(1.0_dp))
      end do
      !$omp end do
      !$omp do schedule(static)
      do leaf_idx = 1_i32, plan%nleaf
        q_max = 0.0_sp
        call gather_near_strengths( &
          plan%near_panels_sp%p0_start(leaf_idx), plan%near_panels_sp%p0_start(leaf_idx + 1_i32) - 1_i32, &
          state%near_q_sp, plan%near_panels_sp%p0_src_idx, plan%near_panels_sp%inv_area, state%near_p0_sigma, q_max &
          )
        call gather_near_strengths( &
          plan%near_panels_sp%pt_start(leaf_idx), plan%near_panels_sp%pt_start(leaf_idx + 1_i32) - 1_i32, &
          state%near_q_sp, plan%near_panels_sp%pt_src_idx, plan%near_panels_sp%pt_w, state%near_pt_q, q_max &
          )
        state%near_leaf_active(leaf_idx) = merge(1_i32, 0_i32, q_max > 0.0_sp)
      end do
      !$omp end do
    else if (plan%panel_source) then
      !$omp do schedule(static)
      do leaf_idx = 1_i32, plan%nleaf
        active = .false.
        b0 = plan%near_source_start(leaf_idx)
        e0 = plan%near_source_start(leaf_idx + 1_i32) - 1_i32
        do m = b0, e0
          idx = plan%near_source_idx(m)
          qv = state%src_q(idx)
          if (abs(qv) > tiny(1.0_dp)) then
            state%near_dp_sigma(m) = qv*plan%near_panels%inv_area(m)
            active = .true.
          else
            state%near_dp_sigma(m) = 0.0_dp
          end if
        end do
        state%near_leaf_active(leaf_idx) = merge(1_i32, 0_i32, active)
      end do
      !$omp end do
    else
      !$omp do schedule(static)
      do leaf_idx = 1_i32, plan%nleaf
        state%near_leaf_active(leaf_idx) = 1_i32
      end do
      !$omp end do
    end if
  end subroutine refresh_near_field_strengths

  !> 近接 source の表の first から last へ、電荷 q(src_idx) と重みの積を書く。q_max は渡した値と |q| の最大。
  subroutine gather_near_strengths(first, last, q, src_idx, weight, strength, q_max)
    integer(i32), intent(in) :: first, last
    real(sp), contiguous, intent(in) :: q(:), weight(:)
    integer(i32), contiguous, intent(in) :: src_idx(:)
    real(sp), contiguous, intent(inout) :: strength(:)
    real(sp), intent(inout) :: q_max
    real(sp) :: q_m
    integer(i32) :: m

    !$omp simd private(q_m) reduction(max:q_max)
    do m = first, last
      q_m = q(src_idx(m))
      strength(m) = q_m*weight(m)
      q_max = max(q_max, abs(q_m))
    end do
  end subroutine gather_near_strengths

  !> 局所展開を評価用の木 target_tree（plan%target_tree か plan%source_tree）の根から葉へ L2L で下ろす。
  subroutine l2l_downward_pass(plan, target_tree, state)
    type(fmm_plan_type), intent(in) :: plan
    type(fmm_tree_type), intent(in) :: target_tree
    type(fmm_state_type), intent(inout) :: state
    integer(i32) :: depth, level_pos, level_start_pos, level_end_pos
    integer(i32) :: node_idx, parent_node, alpha_idx, term_idx, gamma_idx, delta_idx
    real(dp) :: parent_local(plan%ncoef), local_acc(plan%ncoef)
    logical :: parent_active, node_active

    if (target_tree%max_depth <= 0_i32) return

    do depth = 1_i32, target_tree%max_depth
      level_start_pos = target_tree%level_start(depth + 1_i32)
      level_end_pos = target_tree%level_start(depth + 2_i32) - 1_i32
      !$omp do schedule(static)
      do level_pos = level_start_pos, level_end_pos
        node_idx = target_tree%level_nodes(level_pos)
        parent_node = target_tree%parent(node_idx)
        if (parent_node <= 0_i32) cycle
        parent_active = state%local_active(parent_node) /= 0_i32
        node_active = state%local_active(node_idx) /= 0_i32
        if (.not. parent_active .and. .not. node_active) cycle
        parent_local = state%local(:, parent_node)
        local_acc = state%local(:, node_idx)
        if (parent_active) then
          do alpha_idx = 1_i32, plan%ncoef
            do term_idx = 1_i32, plan%l2l_term_count(alpha_idx)
              gamma_idx = plan%l2l_gamma_list(term_idx, alpha_idx)
              delta_idx = plan%l2l_delta_list(term_idx, alpha_idx)
              local_acc(alpha_idx) = local_acc(alpha_idx) + parent_local(gamma_idx) &
                                     *plan%target_shift_monomial(delta_idx, node_idx)
            end do
          end do
        end if
        node_active = coefficient_vector_is_active(local_acc)
        state%local(:, node_idx) = local_acc
        state%local_active(node_idx) = merge(1_i32, 0_i32, node_active)
      end do
      !$omp end do
    end do
  end subroutine l2l_downward_pass

  pure logical function coefficient_vector_is_active(coeff)
    real(dp), intent(in) :: coeff(:)

    coefficient_vector_is_active = any(coeff /= 0.0d0)
  end function coefficient_vector_is_active

end module bem_coulomb_fmm_state_ops
