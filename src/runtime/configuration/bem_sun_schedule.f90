!> 月の日周に沿って太陽方向を動かす。局所系は x=東、y=北、z=上（照射セル上端面の外向き法線）。
!!
!! 時角 h(t) = h0 + 360 t / period、緯度 phi、赤緯 delta として、太陽方向の単位ベクトルは
!! s = (-cos(delta) sin(h), cos(phi) sin(delta) - sin(phi) cos(delta) cos(h), sin(phi) sin(delta) + cos(phi) cos(delta) cos(h))。
!! 光線は -s、太陽風は太陽から来るので drift は -|v| s（光行差は入れない）、太陽高度は asin(s_z)。
!! 状態は simulated_time だけで決まるので、checkpoint からの再開は同じ予定を続ける。
module bem_sun_schedule
  use bem_kinds, only: dp, i32
  use bem_constants, only: pi
  use bem_app_config_types, only: app_config, sun_schedule_config
  implicit none
  private

  real(dp), parameter :: deg2rad = pi/180.0_dp

  public :: sun_schedule_active
  public :: sun_hour_angle_deg
  public :: sun_unit_vector
  public :: sun_elevation_deg, night_capable
  public :: field_line_contact_from_hour_angle
  public :: sun_min_elevation_deg
  public :: apply_sun_schedule
  public :: require_sun_above_minimum
  public :: photo_ray_periodic_crossings
  public :: require_photo_ray_reach

contains

  pure logical function sun_schedule_active(sun) result(active)
    type(sun_schedule_config), intent(in) :: sun

    active = trim(sun%model) == 'diurnal'
  end function sun_schedule_active

  !> 時刻 time_s [s] の時角を (-180, 180] [deg] で返す。
  pure real(dp) function sun_hour_angle_deg(sun, time_s) result(hour_angle)
    type(sun_schedule_config), intent(in) :: sun
    real(dp), intent(in) :: time_s

    hour_angle = 180.0_dp - modulo(180.0_dp - unwrapped_hour_angle_deg(sun, time_s), 360.0_dp)
  end function sun_hour_angle_deg

  pure function sun_unit_vector(sun, time_s) result(s)
    type(sun_schedule_config), intent(in) :: sun
    real(dp), intent(in) :: time_s
    real(dp) :: s(3), h, phi, delta

    h = unwrapped_hour_angle_deg(sun, time_s)*deg2rad
    phi = sun%latitude_deg*deg2rad
    delta = sun%declination_deg*deg2rad
    s(1) = -cos(delta)*sin(h)
    s(2) = cos(phi)*sin(delta) - sin(phi)*cos(delta)*cos(h)
    s(3) = sin(phi)*sin(delta) + cos(phi)*cos(delta)*cos(h)
  end function sun_unit_vector

  pure real(dp) function sun_elevation_deg(sun, time_s) result(elevation)
    type(sun_schedule_config), intent(in) :: sun
    real(dp), intent(in) :: time_s
    real(dp) :: s(3)

    s = sun_unit_vector(sun, time_s)
    elevation = asin(max(-1.0_dp, min(1.0_dp, s(3))))/deg2rad
  end function sun_elevation_deg

  !> [t0, t1] の太陽高度の最小値 [deg]。s_z は cos(h) について単調増加なので、区間内の cos(h) の最小で決まる。
  pure real(dp) function sun_min_elevation_deg(sun, t0, t1) result(elevation)
    type(sun_schedule_config), intent(in) :: sun
    real(dp), intent(in) :: t0, t1
    real(dp) :: h0, h1, cos_min, phi, delta, midnight

    h0 = unwrapped_hour_angle_deg(sun, min(t0, t1))
    h1 = unwrapped_hour_angle_deg(sun, max(t0, t1))
    ! 区間が真夜中 (h = 180 + 360 k) を含めば cos(h) = -1。
    midnight = 180.0_dp + 360.0_dp*real(ceiling((h0 - 180.0_dp)/360.0_dp), dp)
    if (midnight <= h1) then
      cos_min = -1.0_dp
    else
      cos_min = min(cos(h0*deg2rad), cos(h1*deg2rad))
    end if
    phi = sun%latitude_deg*deg2rad
    delta = sun%declination_deg*deg2rad
    elevation = asin(max(-1.0_dp, min(1.0_dp, sin(phi)*sin(delta) + cos(phi)*cos(delta)*cos_min)))/deg2rad
  end function sun_min_elevation_deg

  !> app の複製に時刻 time_s の太陽を入れる。光電子種の光線を -s、太陽風種の drift を -|v| s にし、
  !! couple_sheath なら外部シースの太陽高度も合わせる。drift の速さは渡された app の値（設定値）を保つ。
  subroutine apply_sun_schedule(app, time_s)
    type(app_config), intent(inout) :: app
    real(dp), intent(in) :: time_s
    real(dp) :: s(3), speed
    integer :: i, idx

    if (.not. sun_schedule_active(app%sun)) return
    s = sun_unit_vector(app%sun, time_s)
    if (night_capable(app)) then
      if (s(3) <= 32.0_dp*epsilon(1.0_dp)) then
        app%surface_current%photoelectron_source_scale = 0.0_dp
        do i = 1, size(app%sun%photo_species_idx)
          app%particle_species(app%sun%photo_species_idx(i))%emit_current_density_a_m2 = 0.0_dp
        end do
      else if (size(app%sun%photo_species_idx) > 0) then
        if (photo_ray_periodic_crossings(app%sim%box_min, app%sim%box_max, s) > app%sim%raycast_max_bounce) &
          error stop 'Sunlit batch exceeds particles.raycast.max_bounces. Increase the bounce limit for this grazing angle.'
      end if
    end if
    do i = 1, size(app%sun%photo_species_idx)
      idx = app%sun%photo_species_idx(i)
      app%particle_species(idx)%ray_direction = -s
    end do
    do i = 1, size(app%sun%wind_species_idx)
      idx = app%sun%wind_species_idx(i)
      speed = norm2(app%particle_species(idx)%drift_velocity)
      app%particle_species(idx)%drift_velocity = -speed*s
    end do
    if (app%sun%couple_sheath) then
      app%surface_current%solar_elevation_deg = sun_elevation_deg(app%sun, time_s)
      if (app%surface_current%model == 'fixed_reservoir' .and. &
          app%surface_current%fixed_reservoir_closure == 'field_line') then
        call field_line_contact_from_hour_angle(sun_hour_angle_deg(app%sun, time_s), &
                                                app%surface_current%imf_cone_angle_deg, &
                                                app%surface_current%field_line_x_r, &
                                                app%surface_current%field_line_side)
        app%surface_current%has_field_line_x_r = .true.
      end if
    end if
  end subroutine apply_sun_schedule

  !> (U, B) 面の赤道時角 h [deg]（正午 0、朝 < 0、夕 > 0）と IMF 円錐角 theta_B [deg] から、
  !! 磁力線移流モデルの接点座標 X_perp = -sin(h + theta_B) と半磁力線側 side = sgn(-cos(h + theta_B)) を返す。
  pure subroutine field_line_contact_from_hour_angle(hour_angle_deg, cone_angle_deg, x_r, side)
    real(dp), intent(in) :: hour_angle_deg, cone_angle_deg
    real(dp), intent(out) :: x_r
    integer(i32), intent(out) :: side
    real(dp) :: angle, y_para

    angle = (hour_angle_deg + cone_angle_deg)*deg2rad
    x_r = -sin(angle)
    y_para = -cos(angle)
    side = merge(1_i32, -1_i32, y_para >= 0.0_dp)
  end subroutine field_line_contact_from_hour_angle

  pure logical function night_capable(app)
    type(app_config), intent(in) :: app
    night_capable = app%surface_current%model == 'fixed_reservoir' .and. &
                    (app%surface_current%fixed_reservoir_closure == 'diurnal' .or. &
                     app%surface_current%fixed_reservoir_closure == 'rarefaction' .or. &
                     app%surface_current%fixed_reservoir_closure == 'field_line')
  end function night_capable

  !> この process が進める [t0, t1] で太陽高度が min_elevation_deg を下回るなら停止する。
  !! 光線は上端面から内向きでなければならず、外部根のイオン入口は preflight が最低高度で超音速を確かめている。
  subroutine require_sun_above_minimum(sun, t0, t1)
    type(sun_schedule_config), intent(in) :: sun
    real(dp), intent(in) :: t0, t1
    real(dp) :: elevation
    character(len=256) :: message

    if (.not. sun_schedule_active(sun)) return
    elevation = sun_min_elevation_deg(sun, t0, t1)
    if (elevation >= sun%min_elevation_deg) return
    write (message, '(a,es12.5,a,es12.5,a,f8.3,a,f8.3,a)') 'particles.sun: elevation over t_s=[', t0, ', ', t1, &
      '] falls to ', elevation, ' deg, below particles.sun.min_elevation_deg=', sun%min_elevation_deg, &
      '; shorten run.batch_count or change the schedule.'
    error stop trim(message)
  end subroutine require_sun_above_minimum

  !> 上端面から入った光線が box の高さを下りきるまでに x/y 周期面を越える回数の上限。
  !! 周期面の越境は photo_raycast の bounce に数えるので、低い太陽では particles.raycast.max_bounces を超えうる。
  pure integer(i32) function photo_ray_periodic_crossings(box_min, box_max, s) result(crossings)
    real(dp), intent(in) :: box_min(3), box_max(3), s(3)
    real(dp) :: drop

    crossings = 0_i32
    if (s(3) <= 0.0_dp) return
    drop = (box_max(3) - box_min(3))/s(3)
    crossings = ceiling(min(real(huge(1_i32) - 1_i32, dp), drop*(abs(s(1))/(box_max(1) - box_min(1)) + &
                                                                 abs(s(2))/(box_max(2) - box_min(2)))), kind=i32) + 1_i32
  end function photo_ray_periodic_crossings

  !> [t0, t1] で太陽を追う光線が床まで届く前に bounce 上限で消えるなら停止する。区間を細かく見て最大の越境回数を使う。
  !! 届かない光線は放出されないので、放出量が sin(高度) からずれ、zero_current では放出の目標を置けなくなる。
  subroutine require_photo_ray_reach(app, t0, t1)
    type(app_config), intent(in) :: app
    real(dp), intent(in) :: t0, t1
    integer, parameter :: samples = 4096
    integer :: i
    integer(i32) :: crossings
    real(dp) :: t
    character(len=320) :: message

    if (.not. sun_schedule_active(app%sun)) return
    if (size(app%sun%photo_species_idx) == 0) return
    if (night_capable(app)) return ! Check the actual sunlit trial times instead of sampling across the horizon.
    crossings = 0_i32
    do i = 0, samples
      t = t0 + (t1 - t0)*real(i, dp)/real(samples, dp)
      crossings = max(crossings, photo_ray_periodic_crossings(app%sim%box_min, app%sim%box_max, &
                                                              sun_unit_vector(app%sun, t)))
    end do
    if (crossings <= app%sim%raycast_max_bounce) return
    write (message, '(a,i0,a,es12.5,a,es12.5,a,i0,a)') 'particles.sun: photo rays need up to ', crossings, &
      ' periodic crossings over t_s=[', t0, ', ', t1, '] but particles.raycast.max_bounces=', &
      app%sim%raycast_max_bounce, '; raise max_bounces or particles.sun.min_elevation_deg.'
    error stop trim(message)
  end subroutine require_photo_ray_reach

  pure real(dp) function unwrapped_hour_angle_deg(sun, time_s) result(hour_angle)
    type(sun_schedule_config), intent(in) :: sun
    real(dp), intent(in) :: time_s

    hour_angle = sun%hour_angle_at_start_deg + 360.0_dp*time_s/sun%period_s
  end function unwrapped_hour_angle_deg

end module bem_sun_schedule
