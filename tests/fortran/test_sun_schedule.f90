!> 日周の太陽方向（x=東、y=北、z=上）と、設定の複製へ入れる光線・drift・太陽高度を検証する。
program test_sun_schedule
  use bem_kinds, only: dp, i32
  use bem_app_config_types, only: app_config, sun_schedule_config, particle_species_spec
  use bem_sun_schedule, only: sun_unit_vector, sun_elevation_deg, sun_hour_angle_deg, sun_min_elevation_deg, &
                              apply_sun_schedule, require_sun_above_minimum, photo_ray_periodic_crossings
  use test_support, only: test_init, test_begin, test_end, test_summary, assert_true, assert_close_dp, &
                          assert_allclose_1d, run_self_probe, file_contains, delete_file_if_exists
  implicit none

  real(dp), parameter :: tol = 1.0e-12_dp
  real(dp), parameter :: r = sqrt(0.5_dp)
  character(len=*), parameter :: probe_log = 'test_sun_schedule_probe_tmp.log'
  type(sun_schedule_config) :: sun
  type(app_config) :: app
  character(len=64) :: run_mode
  integer :: probe_exit

  call get_command_argument(1, run_mode)
  if (trim(run_mode) == '--below-minimum-probe') then
    sun = diurnal_sun(-80.0_dp, 360.0_dp)
    ! h は -80 から +100 (t=180 s) へ進み、日没 (h=+90) を越える。
    call require_sun_above_minimum(sun, 0.0_dp, 180.0_dp)
    error stop 'below-minimum probe unexpectedly completed'
  end if

  call test_init(6)

  call test_begin('noon_and_symmetric_hours_at_equator')
  sun = diurnal_sun(0.0_dp, 360.0_dp)
  call assert_allclose_1d(sun_unit_vector(sun, 0.0_dp), [0.0_dp, 0.0_dp, 1.0_dp], tol, 'noon sun at zenith')
  call assert_close_dp(sun_elevation_deg(sun, 0.0_dp), 90.0_dp, 1.0e-9_dp, 'noon elevation')
  ! 午前 (h=-45) の太陽は東 (+x) にある。午後 (h=+45) は西で、高度は対称。
  call assert_allclose_1d(sun_unit_vector(sun, -45.0_dp), [r, 0.0_dp, r], tol, 'morning sun in the east')
  call assert_close_dp(sun_elevation_deg(sun, -45.0_dp), 45.0_dp, 1.0e-9_dp, 'morning elevation')
  call assert_allclose_1d(sun_unit_vector(sun, 45.0_dp), [-r, 0.0_dp, r], tol, 'afternoon sun in the west')
  call assert_close_dp(sun_elevation_deg(sun, 45.0_dp), 45.0_dp, 1.0e-9_dp, 'afternoon elevation')
  call test_end()

  call test_begin('hour_angle_advances_with_time_and_wraps')
  ! 周期 720 s では 1 s あたり 0.5 deg 進む。
  sun = diurnal_sun(-80.0_dp, 720.0_dp)
  call assert_close_dp(sun_hour_angle_deg(sun, 160.0_dp), 0.0_dp, tol, 'noon after 80 deg')
  sun = diurnal_sun(170.0_dp, 360.0_dp)
  call assert_close_dp(sun_hour_angle_deg(sun, 20.0_dp), -170.0_dp, tol, 'hour angle wraps into (-180, 180]')
  call assert_close_dp(sun_hour_angle_deg(sun, 10.0_dp), 180.0_dp, tol, 'midnight is +180')
  call test_end()

  call test_begin('latitude_and_declination')
  ! 緯度 30 deg、赤緯 0 の南中高度は 60 deg で、太陽は南 (-y) へ傾く。
  sun = diurnal_sun(0.0_dp, 360.0_dp)
  sun%latitude_deg = 30.0_dp
  call assert_close_dp(sun_elevation_deg(sun, 0.0_dp), 60.0_dp, 1.0e-9_dp, 'noon elevation at 30 deg latitude')
  call assert_true(dot_product(sun_unit_vector(sun, 0.0_dp), [0.0_dp, 1.0_dp, 0.0_dp]) < 0.0_dp, 'northern site sees the sun south')
  ! 赤緯が緯度と等しければ南中で天頂。
  sun%declination_deg = 30.0_dp
  call assert_close_dp(sun_elevation_deg(sun, 0.0_dp), 90.0_dp, 1.0e-6_dp, 'zenith when declination equals latitude')
  call test_end()

  call test_begin('minimum_elevation_over_window')
  sun = diurnal_sun(-80.0_dp, 360.0_dp)
  ! h in [-80, -10]: 最小は始点の 10 deg。
  call assert_close_dp(sun_min_elevation_deg(sun, 0.0_dp, 70.0_dp), 10.0_dp, 1.0e-9_dp, 'morning window minimum')
  ! h in [-60, +70]: 最小は終点の 20 deg（南中を挟んでも端点で決まる）。
  call assert_close_dp(sun_min_elevation_deg(sun, 20.0_dp, 150.0_dp), 20.0_dp, 1.0e-9_dp, 'window across noon')
  ! 真夜中 (h=180) を含めば最小は -90 deg。
  call assert_close_dp(sun_min_elevation_deg(sun, 0.0_dp, 300.0_dp), -90.0_dp, 1.0e-9_dp, 'window across midnight')
  call require_sun_above_minimum(sun, 0.0_dp, 70.0_dp)
  call run_self_probe('--below-minimum-probe', probe_log, probe_exit)
  call assert_true(probe_exit /= 0, 'sun below the minimum must stop the run start')
  call assert_true(file_contains(probe_log, 'below particles.sun.min_elevation_deg'), 'minimum elevation diagnostic')
  call delete_file_if_exists(probe_log)
  call test_end()

  call test_begin('apply_sets_ray_wind_and_sheath_elevation')
  allocate (app%particle_species(3))
  app%n_particle_species = 3_i32
  app%particle_species = particle_species_spec()
  app%particle_species(1)%drift_velocity = [0.0_dp, 0.0_dp, -4.0e5_dp]
  app%particle_species(2)%drift_velocity = [3.0e5_dp, 0.0_dp, -3.0e5_dp]
  app%particle_species(3)%ray_direction = [0.0_dp, 0.0_dp, -1.0_dp]
  app%surface_current%solar_elevation_deg = 90.0_dp
  app%sun = diurnal_sun(-45.0_dp, 360.0_dp)
  app%sun%photo_species_idx = [3_i32]
  app%sun%wind_species_idx = [1_i32, 2_i32]
  call apply_sun_schedule(app, 0.0_dp)
  call assert_allclose_1d(app%particle_species(3)%ray_direction, [-r, 0.0_dp, -r], tol, 'ray points away from the sun')
  ! 太陽風は太陽から来る。速さは設定値を保つ。
  call assert_allclose_1d(app%particle_species(1)%drift_velocity, [-4.0e5_dp*r, 0.0_dp, -4.0e5_dp*r], 1.0e-6_dp, &
                          'wind drift from the morning sun')
  call assert_close_dp(norm2(app%particle_species(2)%drift_velocity), sqrt(2.0_dp)*3.0e5_dp, 1.0e-6_dp, &
                       'wind speed is kept')
  call assert_close_dp(app%surface_current%solar_elevation_deg, 45.0_dp, 1.0e-9_dp, 'sheath elevation follows the sun')
  app%sun%couple_sheath = .false.
  app%surface_current%solar_elevation_deg = 30.0_dp
  call apply_sun_schedule(app, 45.0_dp)
  call assert_allclose_1d(app%particle_species(3)%ray_direction, [0.0_dp, 0.0_dp, -1.0_dp], tol, 'noon ray')
  call assert_close_dp(app%surface_current%solar_elevation_deg, 30.0_dp, 0.0_dp, 'uncoupled sheath keeps its elevation')
  call test_end()

  call test_begin('photo_ray_periodic_crossings')
  ! 高さ 10 L の box で高度 45 deg の東からの光線は、水平に 10 L 進み x 周期面を 10 回越える（+1 は端の余裕）。
  call assert_true(abs(photo_ray_periodic_crossings([0.0_dp, 0.0_dp, 0.0_dp], [1.0_dp, 1.0_dp, 10.0_dp], [r, 0.0_dp, r]) &
                       - 11) <= 1, 'crossings at 45 deg')
  call assert_true(photo_ray_periodic_crossings([0.0_dp, 0.0_dp, 0.0_dp], [1.0_dp, 1.0_dp, 10.0_dp], &
                                                [0.0_dp, 0.0_dp, 1.0_dp]) == 1, 'no crossing at zenith')
  call test_end()

  call test_summary()

contains

  !> 赤道・赤緯 0 で、時刻 0 の時角 [deg] と周期 [s] を指定した日周の太陽。
  function diurnal_sun(hour_angle_deg, period_s) result(s)
    real(dp), intent(in) :: hour_angle_deg, period_s
    type(sun_schedule_config) :: s

    s%model = 'diurnal'
    s%hour_angle_at_start_deg = hour_angle_deg
    s%period_s = period_s
  end function diurnal_sun

end program test_sun_schedule
