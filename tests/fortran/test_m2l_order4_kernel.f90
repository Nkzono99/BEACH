!> 展開次数 4 の生成 M2L カーネルを、plan の添字表を使う汎用ループと比べる。SP カーネルは調和関数の微分で比べる。
program test_m2l_order4_kernel
  use bem_kinds, only: dp, sp, i32
  use bem_coulomb_fmm_types, only: fmm_plan_type
  use bem_coulomb_fmm_basis, only: initialize_basis_tables, compute_laplace_derivatives_batch, laplace_batch_width
  use bem_coulomb_fmm_m2l_order4, only: m2l_lane_step_order4, m2l_lane_step_order4_harmonic_sp, &
                                        m2l_group_order4_avx512, m2l_fold_multipole_order4, m2l_unfold_local_order4, &
                                        m2l_harmonic_ncoef, m2l_harmonic_nderiv, m2l_harmonic_coef, m2l_harmonic_deriv
  use test_support, only: test_init, test_begin, test_end, test_summary, assert_true
  implicit none
  type(fmm_plan_type), allocatable :: plan
  real(dp) :: coeff(4, 35), deriv(4, 165), acc(4, 35), reference(4, 35)
  integer(i32) :: alpha_idx, beta_idx

  call test_init(3)
  call test_begin('generated_kernel_matches_plan_index_table')
  allocate (plan)
  call initialize_basis_tables(plan, 4_i32)
  call assert_true(plan%ncoef == 35_i32 .and. plan%nderiv == 165_i32, 'order 4 has 35 coefficients and 165 derivatives')
  ! Distinct values in every slot, so any swapped index shows up.
  coeff = reshape([(sin(1.3_dp*real(alpha_idx, dp)), alpha_idx=1, size(coeff))], shape(coeff))
  deriv = reshape([(cos(0.7_dp*real(alpha_idx, dp)), alpha_idx=1, size(deriv))], shape(deriv))
  acc = reshape([(0.01_dp*real(alpha_idx, dp), alpha_idx=1, size(acc))], shape(acc))
  reference = acc
  do beta_idx = 1_i32, 35_i32
    do alpha_idx = 1_i32, 35_i32
      reference(:, alpha_idx) = reference(:, alpha_idx) + &
                                coeff(:, beta_idx)*deriv(:, plan%alpha_beta_deriv_idx(alpha_idx, beta_idx))
    end do
  end do
  call m2l_lane_step_order4(coeff, deriv, acc)
  ! A wrong derivative index changes a coefficient by O(1); only rounding (FMA contraction) may differ.
  call assert_true(maxval(abs(acc - reference)) <= 1.0e-13_dp, &
                   'generated order-4 kernel does not follow alpha_beta_deriv_idx')
  call test_end()

  call test_begin('harmonic_kernel_matches_full_kernel')
  call assert_harmonic_kernel_matches_full_sum()
  call test_end()

  call test_begin('avx512_group_kernel_matches_lane_steps')
  call assert_group_kernel_matches_lane_steps()
  call test_end()
  call test_summary()

contains

  !> 1/r の微分では、折り畳んだ係数 25 個と微分 81 個の計算が、35 個と 165 個の計算と丸めの範囲で一致する。
  subroutine assert_harmonic_kernel_matches_full_sum()
    integer(i32), parameter :: lanes = laplace_batch_width
    real(dp) :: rx(lanes), ry(lanes), rz(lanes), full_deriv(lanes, 165), full_coeff(lanes, 35), full_acc(lanes, 35)
    real(dp) :: folded(35), local(35), magnitude(35)
    real(sp) :: h_coeff(lanes, m2l_harmonic_ncoef), h_deriv(lanes, m2l_harmonic_nderiv), h_acc(lanes, m2l_harmonic_ncoef)
    integer(i32) :: lane

    do lane = 1_i32, lanes
      rx(lane) = 1.7_dp*cos(1.1_dp*real(lane, dp))
      ry(lane) = 1.7_dp*sin(1.1_dp*real(lane, dp))
      rz(lane) = 0.4_dp*real(lane - 4_i32, dp)
    end do
    plan%options%softening = 0.0_dp
    call compute_laplace_derivatives_batch(plan, rx, ry, rz, full_deriv)
    full_coeff = reshape([(sin(1.3_dp*real(alpha_idx, dp)), alpha_idx=1, size(full_coeff))], shape(full_coeff))
    full_acc = 0.0_dp
    do beta_idx = 1_i32, 35_i32
      do alpha_idx = 1_i32, 35_i32
        full_acc(:, alpha_idx) = full_acc(:, alpha_idx) + &
                                 full_coeff(:, beta_idx)*full_deriv(:, plan%alpha_beta_deriv_idx(alpha_idx, beta_idx))
      end do
    end do

    do lane = 1_i32, lanes
      folded = full_coeff(lane, :)
      call m2l_fold_multipole_order4(folded)
      h_coeff(lane, :) = real(folded(m2l_harmonic_coef), sp)
    end do
    h_deriv = real(full_deriv(:, m2l_harmonic_deriv), sp)
    h_acc = 0.0_sp
    call m2l_lane_step_order4_harmonic_sp(h_coeff, h_deriv, h_acc)
    do lane = 1_i32, lanes
      local(m2l_harmonic_coef) = real(h_acc(lane, :), dp)
      call m2l_unfold_local_order4(local)
      do alpha_idx = 1_i32, 35_i32
        magnitude(alpha_idx) = sum(abs(full_coeff(lane, :)*full_deriv(lane, plan%alpha_beta_deriv_idx(alpha_idx, :))))
      end do
      call assert_true(all(abs(local - full_acc(lane, :)) <= 3.0e-6_dp*magnitude), &
                       'harmonic order-4 kernel differs from the full sum')
    end do
  end subroutine assert_harmonic_kernel_matches_full_sum

  !> 組のない lane、無効な source、全 lane が空の step を含む group で、step ごとの SP カーネルの和と比べる。
  !! AVX-512 のない CPU ではカーネルが 0 を返すことだけを確かめる。
  subroutine assert_group_kernel_matches_lane_steps()
    integer(i32), parameter :: lanes = 8_i32, steps = 5_i32, nodes = 11_i32
    integer(i32) :: source(lanes, steps), active(nodes), lane, step, node, k
    real(sp) :: multipole(m2l_harmonic_ncoef, nodes), group_deriv(lanes, m2l_harmonic_nderiv, steps)
    real(sp) :: step_coeff(lanes, m2l_harmonic_ncoef), expected(lanes, m2l_harmonic_ncoef)
    real(sp) :: group_acc(lanes, m2l_harmonic_ncoef)

    multipole = reshape([(sin(1.3*real(k)), k=1, size(multipole))], shape(multipole))
    group_deriv = reshape([(cos(0.7*real(k)), k=1, size(group_deriv))], shape(group_deriv))
    active = 1_i32
    active(4) = 0_i32
    do step = 1_i32, steps
      do lane = 1_i32, lanes
        source(lane, step) = 1_i32 + modulo(3_i32*lane + 5_i32*step, nodes)
      end do
    end do
    source(6:, 4) = 0_i32
    source(:, 5) = 0_i32
    source(2, 5) = 4_i32

    expected = 0.0_sp
    do step = 1_i32, steps
      step_coeff = 0.0_sp
      do lane = 1_i32, lanes
        node = source(lane, step)
        if (node <= 0_i32) cycle
        if (active(node) /= 0_i32) step_coeff(lane, :) = multipole(:, node)
      end do
      call m2l_lane_step_order4_harmonic_sp(step_coeff, group_deriv(:, :, step), expected)
    end do
    group_acc = -1.0_sp
    if (m2l_group_order4_avx512(steps, source, multipole, active, group_deriv, group_acc) == 0) then
      call assert_true(all(group_acc == -1.0_sp), 'group kernel wrote its result without AVX-512')
    else
      call assert_true(maxval(abs(group_acc - expected)) <= 2.0e-5_sp, &
                       'AVX-512 M2L group kernel differs from the lane steps')
    end if
  end subroutine assert_group_kernel_matches_lane_steps
end program test_m2l_order4_kernel
