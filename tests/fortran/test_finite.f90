!> 粒子の毎刻みと要素配列で使う有限値の判定を、NaN・無限大と、有限の端の値で確かめる。
program test_finite
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_signaling_nan, ieee_positive_inf, &
                                                                              ieee_negative_inf
  use bem_kinds, only: dp
  use bem_finite, only: is_finite, vectors_are_finite, all_finite, vector_strictly_between
  use test_support, only: test_init, test_begin, test_end, test_summary, assert_true
  implicit none

  call test_init(4)

  call test_begin('scalar_values')
  call check_scalars()
  call test_end()

  call test_begin('every_component_of_two_vectors')
  call check_vectors()
  call test_end()

  call test_begin('strictly_between_two_vectors')
  call check_between()
  call test_end()

  ! Every remainder of the SIMD width, with the bad value at every position.
  call test_begin('every_position_of_an_array')
  call check_arrays()
  call test_end()
  call test_summary()

contains

  function bad_values() result(bad)
    real(dp) :: bad(4)

    bad(1) = ieee_value(1.0_dp, ieee_quiet_nan)
    bad(2) = ieee_value(1.0_dp, ieee_signaling_nan)
    bad(3) = ieee_value(1.0_dp, ieee_positive_inf)
    bad(4) = ieee_value(1.0_dp, ieee_negative_inf)
  end function bad_values

  subroutine check_scalars()
    real(dp) :: bad(4)
    integer :: k

    bad = bad_values()
    do k = 1, size(bad)
      call assert_true(.not. is_finite(bad(k)), 'NaN and infinity are not finite')
    end do
    call assert_true(all(is_finite([0.0_dp, -0.0_dp, 1.0_dp, -huge(1.0_dp), huge(1.0_dp), tiny(1.0_dp)])), &
                     'zero and the largest and smallest normal values are finite')
    call assert_true(is_finite(tiny(1.0_dp)*epsilon(1.0_dp)), 'a subnormal value is finite')
  end subroutine check_scalars

  subroutine check_vectors()
    real(dp) :: bad(4), a(3), b(3)
    integer :: k, axis

    bad = bad_values()
    a = [1.0_dp, -huge(1.0_dp), 0.0_dp]
    b = [tiny(1.0_dp), huge(1.0_dp), -2.0_dp]
    call assert_true(vectors_are_finite(a, b), 'finite vectors')
    do k = 1, size(bad)
      do axis = 1, 3
        a = 1.0_dp
        b = 1.0_dp
        a(axis) = bad(k)
        call assert_true(.not. vectors_are_finite(a, b), 'non-finite component in the first vector')
        call assert_true(.not. vectors_are_finite(b, a), 'non-finite component in the second vector')
      end do
    end do
  end subroutine check_vectors

  subroutine check_between()
    real(dp) :: low(3), high(3), x(3), outside(5)
    integer :: k, axis

    low = [-1.0_dp, 0.0_dp, 2.0_dp]
    high = [1.0_dp, 0.5_dp, 4.0_dp]
    call assert_true(vector_strictly_between(0.5_dp*(low + high), low, high), 'centre of the range')
    do axis = 1, 3
      outside = [low(axis), high(axis), low(axis) - 1.0_dp, high(axis) + 1.0_dp, ieee_value(1.0_dp, ieee_quiet_nan)]
      do k = 1, size(outside)
        x = 0.5_dp*(low + high)
        x(axis) = outside(k)
        call assert_true(.not. vector_strictly_between(x, low, high), 'a component on or outside a limit')
      end do
    end do
  end subroutine check_between

  subroutine check_arrays()
    real(dp) :: bad(4), values(0:34)
    integer :: k, n, i

    bad = bad_values()
    call assert_true(all_finite(values(1:0)), 'an empty array')
    do n = 1, 17
      values = bad(1)
      values(1:n) = -huge(1.0_dp)
      call assert_true(all_finite(values(1:n)), 'finite array between non-finite neighbours')
      do i = 1, n
        k = 1 + mod(i, size(bad))
        values(i) = bad(k)
        call assert_true(.not. all_finite(values(1:n)), 'non-finite element in an array')
        values(i) = 0.0_dp
      end do
      values = bad(3)
      values(2:2*n:2) = 1.0_dp
      call assert_true(all_finite(values(2:2*n:2)), 'finite elements at stride 2')
    end do
  end subroutine check_arrays

end program test_finite
