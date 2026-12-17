!> 太陽方向の時間変化（[particles.sun]）の値域、種の役割、領域の前提を検査し、種 index を解決する。
!! 実行区間の太陽高度は再開時刻に依存するので、run 開始時に bem_sun_schedule が検査する。
submodule(bem_app_config_parser) bem_app_config_parser_preflight_sun
  implicit none
contains

  module procedure validate_sun_schedule_config
  integer :: i, idx

  select case (trim(cfg%sun%model))
  case ('fixed')
    if (cfg%sun%has_schedule_keys) then
      call stop_config_error('particles.sun settings other than model require particles.sun.model="diurnal".')
    end if
    allocate (cfg%sun%photo_species_idx(0), cfg%sun%wind_species_idx(0))
    return
  case ('diurnal')
    continue
  case default
    call stop_config_error('particles.sun.model must be "fixed" or "diurnal".')
  end select

  if (.not. (cfg%sun%period_s > 0.0_dp)) call stop_config_error('particles.sun.period_s must be > 0.')
  if (abs(cfg%sun%latitude_deg) > 90.0_dp) call stop_config_error('particles.sun.latitude_deg must be within [-90, 90].')
  if (abs(cfg%sun%declination_deg) > 90.0_dp) then
    call stop_config_error('particles.sun.declination_deg must be within [-90, 90].')
  end if
  if (cfg%surface_current%model == 'fixed_reservoir' .and. &
      (cfg%surface_current%fixed_reservoir_closure == 'diurnal' .or. &
       cfg%surface_current%fixed_reservoir_closure == 'rarefaction' .or. &
       cfg%surface_current%fixed_reservoir_closure == 'field_line')) then
    if (.not. (cfg%sun%min_elevation_deg >= -90.0_dp .and. cfg%sun%min_elevation_deg < 90.0_dp)) &
      call stop_config_error('particles.sun.min_elevation_deg must satisfy -90 <= elevation < 90.')
  else if (.not. (cfg%sun%min_elevation_deg > 0.0_dp .and. cfg%sun%min_elevation_deg < 90.0_dp)) then
    call stop_config_error('particles.sun.min_elevation_deg must satisfy 0 < elevation < 90.')
  end if
  ! 局所系の z は照射セル上端面の外向き法線で、x/y は太陽風の横成分が抜けないよう周期軸に限る。
  if (.not. cfg%sim%use_box .or. any(cfg%sim%bc_low(1:2) /= bc_periodic) .or. &
      any(cfg%sim%bc_high(1:2) /= bc_periodic)) then
    call stop_config_error('particles.sun.model="diurnal" requires a finite [domain] with x/y periodic axes.')
  end if

  if (.not. allocated(cfg%sun%photo_species)) allocate (cfg%sun%photo_species(0))
  if (.not. allocated(cfg%sun%wind_species)) allocate (cfg%sun%wind_species(0))
  if (size(cfg%sun%photo_species) + size(cfg%sun%wind_species) == 0) then
    call stop_config_error('particles.sun.model="diurnal" requires particles.sun.photo_species or '// &
                           'particles.sun.wind_species.')
  end if
  allocate (cfg%sun%photo_species_idx(size(cfg%sun%photo_species)))
  allocate (cfg%sun%wind_species_idx(size(cfg%sun%wind_species)))
  do i = 1, size(cfg%sun%photo_species)
    idx = sun_species_index(cfg, cfg%sun%photo_species(i), 'photo_species')
    if (trim(cfg%particle_species(idx)%source_mode) /= 'photo_raycast' .or. &
        trim(lower_ascii(cfg%particle_species(idx)%inject_face)) /= 'z_high') then
      call stop_config_error('particles.sun.photo_species requires photo_raycast species with source.inject_face="z_high": '// &
                             trim(cfg%sun%photo_species(i)))
    end if
    cfg%sun%photo_species_idx(i) = int(idx, i32)
  end do
  do i = 1, size(cfg%sun%wind_species)
    idx = sun_species_index(cfg, cfg%sun%wind_species(i), 'wind_species')
    if (.not. (norm2(cfg%particle_species(idx)%drift_velocity) > 0.0_dp)) then
      call stop_config_error('particles.sun.wind_species requires a nonzero distribution.drift_velocity_m_s: '// &
                             trim(cfg%sun%wind_species(i)))
    end if
    cfg%sun%wind_species_idx(i) = int(idx, i32)
  end do
  ! 静的な外部根は開始時の太陽で一度だけ解くので、日周に追従させるには外部根の更新が要る。
  if (trim(lower_ascii(cfg%surface_current%model)) == 'zhao_stationary' .and. &
      cfg%surface_current%outflow_refresh_batches <= 0_i32) then
    call stop_config_error('particles.sun.model="diurnal" with sheath.closure="zero_current" requires '// &
                           'sheath.coupling.outflow_refresh_batches > 0.')
  end if
  if (trim(lower_ascii(cfg%surface_current%model)) == 'fixed_reservoir' .and. &
      cfg%surface_current%outflow_refresh_batches <= 0_i32) then
    call stop_config_error('particles.sun.model="diurnal" with sheath.closure="fixed_reservoir" requires '// &
                           'sheath.coupling.outflow_refresh_batches > 0.')
  end if
  end procedure validate_sun_schedule_config

  integer function sun_species_index(cfg, species_key, role) result(species_idx)
    type(app_config), intent(in) :: cfg
    character(len=*), intent(in) :: species_key, role
    integer :: idx

    species_idx = 0
    do idx = 1, cfg%n_particle_species
      if (.not. cfg%particle_species(idx)%enabled) cycle
      if (trim(cfg%particle_species(idx)%species_key) /= trim(species_key)) cycle
      species_idx = idx
      return
    end do
    call stop_config_error('particles.sun.'//role//' references an unknown or disabled species: '//trim(species_key))
  end function sun_species_index

end submodule bem_app_config_parser_preflight_sun
