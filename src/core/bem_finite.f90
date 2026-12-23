!> 粒子の毎刻みと batch ごとの要素配列で使う、有限値と範囲の判定。
!! `ieee_is_finite` は ifx では成分ごとに実行時 library を呼ぶので、指数部の bit を直接見る。
module bem_finite
  use bem_kinds, only: dp, i64
  implicit none
  private

  public :: is_finite
  public :: vectors_are_finite
  public :: all_finite
  public :: vector_strictly_between

  integer(i64), parameter :: exponent_bits = int(z'7FF0000000000000', i64)

contains

  !> x が有限か（NaN でも無限大でもないか）を返す。
  elemental logical function is_finite(x)
    real(dp), intent(in) :: x

    is_finite = iand(transfer(x, 0_i64), exponent_bits) /= exponent_bits
  end function is_finite

  !> 3 成分の a と b がすべて有限か（NaN も無限大もないか）を返す。
  pure logical function vectors_are_finite(a, b) result(finite)
    real(dp), intent(in) :: a(3), b(3)

    ! `all(...)` と書くと ifx は 3 成分を数えるループにするので、成分ごとに書く。
    finite = is_finite(a(1)) .and. is_finite(a(2)) .and. is_finite(a(3)) .and. &
             is_finite(b(1)) .and. is_finite(b(2)) .and. is_finite(b(3))
  end function vectors_are_finite

  !> 3 成分のどれも low より大きく high より小さいかを返す。NaN があれば偽。
  pure logical function vector_strictly_between(x, low, high) result(between)
    real(dp), intent(in) :: x(3), low(3), high(3)

    between = x(1) > low(1) .and. x(1) < high(1) .and. &
              x(2) > low(2) .and. x(2) < high(2) .and. &
              x(3) > low(3) .and. x(3) < high(3)
  end function vector_strictly_between

  !> 配列の全成分が有限かを返す。途中で抜けずに全部を見るので vector 化される。
  pure logical function all_finite(values)
    real(dp), intent(in) :: values(:)
    integer :: i, bad

    bad = 0
    !$omp simd reduction(+:bad)
    do i = 1, size(values)
      bad = bad + merge(1, 0, iand(transfer(values(i), 0_i64), exponent_bits) == exponent_bits)
    end do
    all_finite = bad == 0
  end function all_finite

end module bem_finite
