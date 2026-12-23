!> 単精度の近接場 SIMD カーネル（AVX-512 版と Fortran 版）を、倍精度の解析カーネルと比べる。
!! AVX-512 のない CPU では `*_soa_sp` も Fortran 版を使うので、同じ検査を 2 回行う。
module near_field_single_kernel_cases
  use bem_kinds, only: dp, sp, i32
  use bem_constants, only: k_coulomb
  use bem_panel_geometry, only: panel_geometry_type, init_panel_geometry, panel_geometry_ok
  use bem_panel_kernel, only: panel_field_sum_soa_sp, panel_field_sum_simd_sp, panel_potential_field_translated, &
                              point_field_sum_soa_sp, point_field_sum_simd_sp
  use test_support, only: assert_true
  implicit none
  private

  public :: panel_count
  public :: build_random_panels, check_panel_sums, check_panel_remainders, check_close_panels, check_point_sums

  ! These arrays live in a module, not in the program: with OpenMP, ifx 2023.2 gives an array of the main program a second
  ! copy that its internal procedures use.
  integer(i32), parameter :: panel_count = 75_i32, target_count = 400_i32
  real(dp), parameter :: length = 1.0e-5_dp
  real(sp), parameter :: edge_limit = 0.99_sp
  type(panel_geometry_type) :: geometry(panel_count)
  real(sp), dimension(panel_count) :: vx1, vy1, vz1, vx2, vy2, vz2, vx3, vy3, vz3, nx, ny, nz, two_area, plane_tol
  real(sp), dimension(panel_count) :: edge1, edge2, edge3, ox1, oy1, oz1, ox2, oy2, oz2, ox3, oy3, oz3, sigma
  real(dp) :: charge(panel_count), zero_shift(panel_count)
  integer(i32) :: src_idx(panel_count)

contains

  real(dp) function uniform()
    integer, save :: state = 20240517

    state = int(modulo(16807_8*int(state, 8), 2147483647_8))
    uniform = real(state, dp)/2147483647.0_dp
  end function uniform

  function random_point(scale) result(point)
    real(dp), intent(in) :: scale
    real(dp) :: point(3)
    integer :: axis

    do axis = 1, 3
      point(axis) = scale*(2.0_dp*uniform() - 1.0_dp)
    end do
  end function random_point

  subroutine build_random_panels()
    real(dp) :: corner(3), v(3, 3)
    integer(i32) :: m, status

    m = 0_i32
    do while (m < panel_count)
      corner = random_point(4.0_dp*length)
      v(:, 1) = corner
      v(:, 2) = corner + random_point(length)
      v(:, 3) = corner + random_point(length)
      call init_panel_geometry(v(:, 1), v(:, 2), v(:, 3), geometry(m + 1_i32), status)
      if (status /= panel_geometry_ok) cycle
      ! Keep moderately shaped triangles, as a surface mesh has.
      if (geometry(m + 1_i32)%area < 0.1_dp*maxval(geometry(m + 1_i32)%edge_length)**2) cycle
      m = m + 1_i32
      charge(m) = 1.0e-15_dp*(2.0_dp*uniform() - 1.0_dp)
      src_idx(m) = m
      vx1(m) = real(v(1, 1), sp); vy1(m) = real(v(2, 1), sp); vz1(m) = real(v(3, 1), sp)
      vx2(m) = real(v(1, 2), sp); vy2(m) = real(v(2, 2), sp); vz2(m) = real(v(3, 2), sp)
      vx3(m) = real(v(1, 3), sp); vy3(m) = real(v(2, 3), sp); vz3(m) = real(v(3, 3), sp)
      nx(m) = real(geometry(m)%normal(1), sp); ny(m) = real(geometry(m)%normal(2), sp)
      nz(m) = real(geometry(m)%normal(3), sp)
      two_area(m) = real(2.0_dp*geometry(m)%area, sp)
      edge1(m) = real(geometry(m)%edge_length(1), sp)
      edge2(m) = real(geometry(m)%edge_length(2), sp)
      edge3(m) = real(geometry(m)%edge_length(3), sp)
      plane_tol(m) = 64.0_sp*epsilon(1.0_sp)*max(edge1(m), edge2(m), edge3(m))
      ox1(m) = real(geometry(m)%edge_outward(1, 1), sp); oy1(m) = real(geometry(m)%edge_outward(2, 1), sp)
      oz1(m) = real(geometry(m)%edge_outward(3, 1), sp)
      ox2(m) = real(geometry(m)%edge_outward(1, 2), sp); oy2(m) = real(geometry(m)%edge_outward(2, 2), sp)
      oz2(m) = real(geometry(m)%edge_outward(3, 2), sp)
      ox3(m) = real(geometry(m)%edge_outward(1, 3), sp); oy3(m) = real(geometry(m)%edge_outward(2, 3), sp)
      oz3(m) = real(geometry(m)%edge_outward(3, 3), sp)
      sigma(m) = real(charge(m)/geometry(m)%area, sp)
    end do
    zero_shift = 0.0_dp
  end subroutine build_random_panels

  !> 呼び出し側と同じ式で、AVX-512 版か Fortran 版の和を求める。
  subroutine panel_sum(portable, count, target, field)
    logical, intent(in) :: portable
    integer(i32), intent(in) :: count
    real(dp), intent(in) :: target(3)
    real(dp), intent(out) :: field(3)
    real(sp) :: field_sum(3)
    real(dp) :: phi, one(3)
    integer(i32) :: left_out(panel_count), any_left_out, m

    field = 0.0_dp
    if (.not. portable) then
      call panel_field_sum_soa_sp( &
        count, vx1, vy1, vz1, vx2, vy2, vz2, vx3, vy3, vz3, nx, ny, nz, two_area, plane_tol, &
        edge1, edge2, edge3, ox1, oy1, oz1, ox2, oy2, oz2, ox3, oy3, oz3, sigma, 1.0_dp, &
        src_idx, charge, geometry, [0_i32, 0_i32], zero_shift, zero_shift, target, target, field(1), field(2), field(3) &
        )
      return
    end if
    left_out = -1_i32
    call panel_field_sum_simd_sp( &
      count, vx1, vy1, vz1, vx2, vy2, vz2, vx3, vy3, vz3, nx, ny, nz, two_area, plane_tol, &
      edge1, edge2, edge3, ox1, oy1, oz1, ox2, oy2, oz2, ox3, oy3, oz3, sigma, real(target, sp), field_sum, &
      left_out, any_left_out &
      )
    field = real(field_sum, dp)
    call assert_true(any_left_out == maxval(left_out(1:count)) .and. all(left_out(count + 1_i32:) == -1_i32), &
                     'left-out flags do not match the panels of the sum')
    do m = 1_i32, count
      if (left_out(m) == 0_i32) cycle
      call panel_potential_field_translated(geometry(m), [0.0_dp, 0.0_dp, 0.0_dp], charge(m), target, phi, one)
      field = field + one/k_coulomb
    end do
  end subroutine panel_sum

  !> 各パネルの場の大きさの和に対する相対誤差。
  real(dp) function panel_sum_error(portable, count, target) result(error)
    logical, intent(in) :: portable
    integer(i32), intent(in) :: count
    real(dp), intent(in) :: target(3)
    real(dp) :: phi, one(3), expected(3), field(3), scale
    integer(i32) :: m

    expected = 0.0_dp
    scale = 0.0_dp
    do m = 1_i32, count
      call panel_potential_field_translated(geometry(m), [0.0_dp, 0.0_dp, 0.0_dp], charge(m), target, phi, one)
      expected = expected + one/k_coulomb
      scale = scale + sqrt(sum(one*one))/k_coulomb
    end do
    call panel_sum(portable, count, target, field)
    error = sqrt(sum((field - expected)**2))/scale
  end function panel_sum_error

  subroutine check_panel_sums(count)
    integer(i32), intent(in) :: count
    real(dp) :: target(3), worst(2)
    integer(i32) :: trial

    worst = 0.0_dp
    do trial = 1_i32, target_count
      target = random_point(5.0_dp*length)
      worst(1) = max(worst(1), panel_sum_error(.false., count, target))
      worst(2) = max(worst(2), panel_sum_error(.true., count, target))
    end do
    write (*, '(a,2es10.2)') 'panel sum relative error (soa, simd): ', worst
    call assert_true(all(worst < 5.0e-6_dp), 'single-precision panel sum differs from the double kernel by 5e-6 or more')
  end subroutine check_panel_sums

  subroutine check_panel_remainders()
    integer(i32) :: count
    real(dp) :: target(3), worst

    worst = 0.0_dp
    do count = 1_i32, 35_i32
      target = random_point(8.0_dp*length)
      worst = max(worst, panel_sum_error(.false., count, target), panel_sum_error(.true., count, target))
    end do
    call assert_true(worst < 5.0e-6_dp, 'panel sum is wrong for a partial SIMD block')
  end subroutine check_panel_remainders

  !> 面上、辺のすぐ外、頂点の真上に置いた target。
  subroutine check_close_panels()
    integer(i32) :: m
    real(dp) :: target(3), worst, along(3)

    worst = 0.0_dp
    do m = 1_i32, panel_count
      target = geometry(m)%centroid
      worst = max(worst, panel_sum_error(.false., panel_count, target), panel_sum_error(.true., panel_count, target))
      along = 0.5_dp*(geometry(m)%vertex(:, 1) + geometry(m)%vertex(:, 2))
      target = along + 1.0e-3_dp*geometry(m)%edge_length(1)*(geometry(m)%edge_outward(:, 1) + geometry(m)%normal)
      worst = max(worst, panel_sum_error(.false., panel_count, target), panel_sum_error(.true., panel_count, target))
      target = geometry(m)%centroid + 1.0e-4_dp*geometry(m)%edge_length(1)*geometry(m)%normal
      worst = max(worst, panel_sum_error(.false., panel_count, target), panel_sum_error(.true., panel_count, target))
    end do
    write (*, '(a,es10.2)') 'panel sum relative error next to a panel: ', worst
    call assert_true(worst < 2.0e-5_dp, 'panel sum next to a panel differs from the double kernel')
  end subroutine check_close_panels

  subroutine check_point_sums()
    integer(i32), parameter :: point_count = 203_i32
    real(sp) :: px(point_count), py(point_count), pz(point_count), pq(point_count), field_sum(3)
    real(dp) :: target(3), position(3), d(3), expected(3), field(3), one(3), scale, worst(2)
    integer(i32) :: trial, m, count

    do m = 1_i32, point_count
      position = random_point(4.0_dp*length)
      px(m) = real(position(1), sp); py(m) = real(position(2), sp); pz(m) = real(position(3), sp)
      pq(m) = real(2.0_dp*uniform() - 1.0_dp, sp)
    end do
    worst = 0.0_dp
    do trial = 1_i32, target_count
      count = 1_i32 + modulo(trial, point_count)
      target = random_point(length) + [0.0_dp, 0.0_dp, 6.0_dp*length]
      expected = 0.0_dp
      scale = 0.0_dp
      do m = 1_i32, count
        d = target - real([px(m), py(m), pz(m)], dp)
        one = real(pq(m), dp)*d/sqrt(sum(d*d))**3
        expected = expected + one
        scale = scale + sqrt(sum(one*one))
      end do
      field = 0.0_dp
      call point_field_sum_soa_sp(count, px, py, pz, pq, 1.0_dp, target, field(1), field(2), field(3))
      worst(1) = max(worst(1), sqrt(sum((field - expected)**2))/scale)
      call point_field_sum_simd_sp(count, px, py, pz, pq, real(target, sp), field_sum)
      worst(2) = max(worst(2), sqrt(sum((real(field_sum, dp) - expected)**2))/scale)
    end do
    write (*, '(a,2es10.2)') 'point sum relative error (soa, simd): ', worst
    call assert_true(all(worst < 1.0e-6_dp), 'single-precision point sum differs from the double sum by 1e-6 or more')
  end subroutine check_point_sums

end module near_field_single_kernel_cases

program test_near_field_single_kernels
  use near_field_single_kernel_cases, only: panel_count, build_random_panels, check_panel_sums, check_panel_remainders, &
                                            check_close_panels, check_point_sums
  use test_support, only: test_init, test_begin, test_end, test_summary
  implicit none

  call test_init(4)
  call build_random_panels()

  call test_begin('panel_sum_matches_double_kernel')
  call check_panel_sums(panel_count)
  call test_end()

  ! Every remainder of the SIMD width, and nothing outside the first `count` entries.
  call test_begin('panel_sum_handles_every_remainder')
  call check_panel_remainders()
  call test_end()

  call test_begin('close_panels_go_to_double_kernel')
  call check_close_panels()
  call test_end()

  call test_begin('point_sum_matches_double_sum')
  call check_point_sums()
  call test_end()
  call test_summary()
end program test_near_field_single_kernels
