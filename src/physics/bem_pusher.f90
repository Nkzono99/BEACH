!> 荷電粒子の時間発展にBoris法を適用する運動方程式ソルバ。
module bem_pusher
  use bem_kinds, only: dp
  implicit none
contains

  !> 電場半ステップ加速と磁場回転を組み合わせ、1タイムステップ後の速度を計算する。
  !! @param[in] v 現在時刻の粒子速度ベクトル `(vx,vy,vz)` [m/s]。
  !! @param[in] q 粒子1個あたりの電荷 [C]。
  !! @param[in] m 粒子1個あたりの質量 [kg]。
  !! @param[in] dt 時間刻み幅 [s]。
  !! @param[in] e 粒子位置での電場ベクトル [V/m]。
  !! @param[in] b 粒子位置での磁束密度ベクトル [T]。
  !! @param[out] v_new 1ステップ後の更新粒子速度 [m/s]。
  pure subroutine boris_update_velocity(v, q, m, dt, e, b, v_new)
    real(dp), intent(in) :: v(3), q, m, dt, e(3), b(3)
    real(dp), intent(out) :: v_new(3)
    real(dp) :: half_qm_dt, v_minus(3), t(3), s(3), v_prime(3), inv_1pt2

    if (b(1) == 0.0d0 .and. b(2) == 0.0d0 .and. b(3) == 0.0d0) then
      v_new = v + ((q/m)*dt)*e
      return
    end if
    half_qm_dt = (q/m)*(0.5d0*dt)
    v_minus = v + half_qm_dt*e
    t = half_qm_dt*b
    inv_1pt2 = 2.0d0/(1.0d0 + t(1)*t(1) + t(2)*t(2) + t(3)*t(3))
    s = inv_1pt2*t
    v_prime(1) = v_minus(1) + (v_minus(2)*t(3) - v_minus(3)*t(2))
    v_prime(2) = v_minus(2) + (v_minus(3)*t(1) - v_minus(1)*t(3))
    v_prime(3) = v_minus(3) + (v_minus(1)*t(2) - v_minus(2)*t(1))
    v_new(1) = v_minus(1) + (v_prime(2)*s(3) - v_prime(3)*s(2)) + half_qm_dt*e(1)
    v_new(2) = v_minus(2) + (v_prime(3)*s(1) - v_prime(1)*s(3)) + half_qm_dt*e(2)
    v_new(3) = v_minus(3) + (v_prime(1)*s(2) - v_prime(2)*s(1)) + half_qm_dt*e(3)
  end subroutine boris_update_velocity

  !> Boris速度更新を使い、1タイムステップ後の位置・速度を計算する。
  !! @param[in] x 現在時刻の粒子位置ベクトル `(x,y,z)` [m]。
  !! @param[in] v 現在時刻の粒子速度ベクトル `(vx,vy,vz)` [m/s]。
  !! @param[in] q 粒子1個あたりの電荷 [C]。
  !! @param[in] m 粒子1個あたりの質量 [kg]。
  !! @param[in] dt 時間刻み幅 [s]。
  !! @param[in] e 粒子位置での電場ベクトル [V/m]。
  !! @param[in] b 粒子位置での磁束密度ベクトル [T]。
  !! @param[out] x_new 1ステップ後の更新粒子位置 [m]。
  !! @param[out] v_new 1ステップ後の更新粒子速度 [m/s]。
  pure subroutine boris_push(x, v, q, m, dt, e, b, x_new, v_new)
    real(dp), intent(in) :: x(3), v(3), q, m, dt, e(3), b(3)
    real(dp), intent(out) :: x_new(3), v_new(3)
    real(dp) :: dv(3)

    if (b(1) == 0.0d0 .and. b(2) == 0.0d0 .and. b(3) == 0.0d0) then
      dv = ((q/m)*dt)*e
      v_new = v + dv
      x_new = x + dt*(v + 0.5d0*dv)
      return
    end if
    call boris_update_velocity(v, q, m, dt, e, b, v_new)
    x_new = x + 0.5d0*(v + v_new)*dt
  end subroutine boris_push

  !> 3次元ベクトルの外積を返す基本演算。
  !! @param[in] a 左オペランドの3次元ベクトル。
  !! @param[in] b 右オペランドの3次元ベクトル。
  !! @return c 関数の戻り値。
  pure function cross(a, b) result(c)
    real(dp), intent(in) :: a(3), b(3)
    real(dp) :: c(3)
    c(1) = a(2)*b(3) - a(3)*b(2)
    c(2) = a(3)*b(1) - a(1)*b(3)
    c(3) = a(1)*b(2) - a(2)*b(1)
  end function cross

end module bem_pusher
