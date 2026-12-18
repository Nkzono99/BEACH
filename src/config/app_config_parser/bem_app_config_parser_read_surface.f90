!> 領域別の TOML 読み取り。意味検証と派生値の確定は preflight が担当する。
submodule(bem_app_config_parser) bem_app_config_parser_read_surface
  implicit none
contains

  module procedure apply_surface_current_model_toml_table
  type(toml_key), allocatable :: keys(:)
  integer :: ikey
  character(len=:), allocatable :: k

  call table%get_keys(keys)
  do ikey = 1, size(keys)
    k = lower_ascii(trim(keys(ikey)%key))
    select case (trim(k))
    case ('model')
      call get_toml_string(table, keys(ikey), cfg%surface_current%model, 'sheath.closure')
      cfg%surface_current%model = lower_ascii(trim(cfg%surface_current%model))
    case ('zhao_branch')
      call get_toml_string(table, keys(ikey), cfg%surface_current%zhao_branch, 'sheath.zhao.branch')
      cfg%surface_current%zhao_branch = lower_ascii(trim(cfg%surface_current%zhao_branch))
    case ('fixed_reservoir_closure')
      call get_toml_string( &
        table, keys(ikey), cfg%surface_current%fixed_reservoir_closure, 'sheath.fixed_reservoir.closure' &
        )
      cfg%surface_current%fixed_reservoir_closure = lower_ascii(trim(cfg%surface_current%fixed_reservoir_closure))
    case ('fixed_reservoir_height_m')
      call get_toml_real( &
        table, keys(ikey), cfg%surface_current%fixed_reservoir_height_m, 'sheath.fixed_reservoir.height_m' &
        )
    case ('fixed_reservoir_branch')
      call get_toml_string( &
        table, keys(ikey), cfg%surface_current%fixed_reservoir_branch, 'sheath.fixed_reservoir.branch' &
        )
      cfg%surface_current%fixed_reservoir_branch = lower_ascii(trim(cfg%surface_current%fixed_reservoir_branch))
    case ('imf_cone_angle_deg')
      call get_toml_real( &
        table, keys(ikey), cfg%surface_current%imf_cone_angle_deg, 'sheath.fixed_reservoir.imf_cone_angle_deg' &
        )
      cfg%surface_current%has_imf_cone_angle_deg = .true.
    case ('field_line_x_r')
      call get_toml_real( &
        table, keys(ikey), cfg%surface_current%field_line_x_r, 'sheath.fixed_reservoir.field_line_x_r' &
        )
      cfg%surface_current%has_field_line_x_r = .true.
    case ('field_line_side')
      call get_toml_int( &
        table, keys(ikey), cfg%surface_current%field_line_side, 'sheath.fixed_reservoir.field_line_side' &
        )
      cfg%surface_current%has_field_line_side = .true.
    case ('field_line_radius_m')
      call get_toml_real( &
        table, keys(ikey), cfg%surface_current%field_line_radius_m, 'sheath.fixed_reservoir.field_line_radius_m' &
        )
      cfg%surface_current%has_field_line_radius_m = .true.
    case ('field_line_transition')
      call get_toml_string( &
        table, keys(ikey), cfg%surface_current%field_line_transition, 'sheath.fixed_reservoir.field_line_transition' &
        )
      cfg%surface_current%field_line_transition = lower_ascii(trim(cfg%surface_current%field_line_transition))
      cfg%surface_current%has_field_line_transition = .true.
    case ('field_line_gyro_escape')
      call get_toml_logical( &
        table, keys(ikey), cfg%surface_current%field_line_gyro_escape, 'sheath.fixed_reservoir.field_line_gyro_escape' &
        )
      cfg%surface_current%has_field_line_gyro_escape = .true.
    case ('electron_species')
      call get_toml_string( &
        table, keys(ikey), cfg%surface_current%electron_species, 'sheath.species.electron' &
        )
    case ('ion_species')
      call get_toml_string(table, keys(ikey), cfg%surface_current%ion_species, 'sheath.species.ion')
    case ('secondary_electron_species')
      call get_toml_string(table, keys(ikey), cfg%surface_current%secondary_electron_species, &
                           'sheath.species.secondary_electron')
    case ('photoelectron_species')
      call get_toml_string( &
        table, keys(ikey), cfg%surface_current%photoelectron_species, &
        'sheath.species.photoelectron' &
        )
    case ('solar_elevation_deg')
      call get_toml_real( &
        table, keys(ikey), cfg%surface_current%solar_elevation_deg, 'sheath.photoelectrons.solar_elevation_deg' &
        )
    case ('photoelectron_ref_density_m3')
      call get_toml_real( &
        table, keys(ikey), cfg%surface_current%photoelectron_ref_density_m3, &
        'sheath.photoelectrons.ref_density_m3' &
        )
    case ('photoelectron_source_scale')
      call get_toml_real( &
        table, keys(ikey), cfg%surface_current%photoelectron_source_scale, &
        'sheath.photoelectrons.source_scale' &
        )
    case ('reference_area_m2')
      call get_toml_real( &
        table, keys(ikey), cfg%surface_current%reference_area_m2, 'sheath.reference_area_m2' &
        )
      cfg%surface_current%has_reference_area_m2 = .true.
    case ('outflow_refresh_batches')
      call get_toml_int( &
        table, keys(ikey), cfg%surface_current%outflow_refresh_batches, &
        'sheath.coupling.outflow_refresh_batches' &
        )
    case ('include_reflected_electrons')
      call get_toml_logical( &
        table, keys(ikey), cfg%surface_current%include_reflected_electrons, &
        'sheath.coupling.include_reflected_electrons' &
        )
      cfg%surface_current%has_include_reflected_electrons = .true.
    case ('zhao_upstream_band_tolerance')
      call get_toml_real( &
        table, keys(ikey), cfg%surface_current%zhao_upstream_band_tolerance, &
        'sheath.zhao.upstream_band_tolerance' &
        )
    case ('zhao_upstream_field_floor_v_m')
      call get_toml_real( &
        table, keys(ikey), cfg%surface_current%zhao_upstream_field_floor_v_m, &
        'sheath.zhao.upstream_field_floor_v_m' &
        )
    case ('zhao_ion_pressure_factor')
      call get_toml_real( &
        table, keys(ikey), cfg%surface_current%zhao_ion_pressure_factor, &
        'sheath.zhao.ion_pressure_factor' &
        )
    case default
      error stop 'Unknown key in [sheath]: '//trim(keys(ikey)%key)
    end select
  end do
  end procedure apply_surface_current_model_toml_table

  module procedure apply_sun_toml_table
  type(toml_key), allocatable :: keys(:)
  integer :: ikey
  character(len=:), allocatable :: k

  call table%get_keys(keys)
  do ikey = 1, size(keys)
    k = lower_ascii(trim(keys(ikey)%key))
    if (trim(k) /= 'model') cfg%sun%has_schedule_keys = .true.
    select case (trim(k))
    case ('model')
      call get_toml_string(table, keys(ikey), cfg%sun%model, 'particles.sun.model')
      cfg%sun%model = lower_ascii(trim(cfg%sun%model))
    case ('period_s')
      call get_toml_real(table, keys(ikey), cfg%sun%period_s, 'particles.sun.period_s')
    case ('hour_angle_at_start_deg')
      call get_toml_real(table, keys(ikey), cfg%sun%hour_angle_at_start_deg, 'particles.sun.hour_angle_at_start_deg')
    case ('latitude_deg')
      call get_toml_real(table, keys(ikey), cfg%sun%latitude_deg, 'particles.sun.latitude_deg')
    case ('declination_deg')
      call get_toml_real(table, keys(ikey), cfg%sun%declination_deg, 'particles.sun.declination_deg')
    case ('min_elevation_deg')
      call get_toml_real(table, keys(ikey), cfg%sun%min_elevation_deg, 'particles.sun.min_elevation_deg')
    case ('photo_species')
      call get_toml_string_array(table, keys(ikey), cfg%sun%photo_species, 'particles.sun.photo_species')
    case ('wind_species')
      call get_toml_string_array(table, keys(ikey), cfg%sun%wind_species, 'particles.sun.wind_species')
    case ('couple_sheath')
      call get_toml_logical(table, keys(ikey), cfg%sun%couple_sheath, 'particles.sun.couple_sheath')
    case default
      error stop 'Unknown key in [particles.sun]: '//trim(keys(ikey)%key)
    end select
  end do
  end procedure apply_sun_toml_table

end submodule bem_app_config_parser_read_surface
