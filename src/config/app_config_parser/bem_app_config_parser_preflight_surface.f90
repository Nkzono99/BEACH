!> lint 済みの表面電流設定について、種の参照と物理モデルの成立条件を検査する。
submodule(bem_app_config_parser) bem_app_config_parser_preflight_surface
  use, intrinsic :: iso_fortran_env, only: error_unit
  use bem_constants, only: qe, k_boltzmann, pi
  use bem_config_helpers, only: resolve_particle_boundaries
  use bem_app_config_types, only: particle_inflow_reservoir, sun_schedule_config
  use bem_external_boundary_contract, only: external_inflow_none
  implicit none
contains

  !> 表面電流モデルの設定を、値域、モデルの選択と組合せ、外部シースのモデル入力、種の役割、流入境界、種の物理条件、
  !! 壁電位 gauge と外部根の更新条件の順に検査する。`none` では値域と選択だけを見て戻る。
  !! Zhao モデルと固定入射モデルは、上流電子・イオン・放出電子の役割と z-high の写像を共有する。
  module procedure validate_surface_current_model_config
  integer :: electron_idx, ion_idx, photo_idx
  logical :: photoelectron_active, secondary_active, fixed_reservoir

  call validate_surface_current_ranges(cfg)
  if (.not. outer_sheath_selected(cfg)) return
  fixed_reservoir = trim(lower_ascii(cfg%surface_current%model)) == 'fixed_reservoir'
  call validate_zhao_model_inputs(cfg, photoelectron_active, secondary_active)
  if (fixed_reservoir) call validate_fixed_reservoir_inputs(cfg, photoelectron_active)
  call resolve_zhao_species_roles(cfg, photoelectron_active, secondary_active, electron_idx, ion_idx, photo_idx)
  call validate_zhao_inflow_boundaries(cfg, photoelectron_active, electron_idx, ion_idx, photo_idx)
  call validate_zhao_species_physics(cfg, photoelectron_active, fixed_reservoir, electron_idx, ion_idx, photo_idx)
  if (photoelectron_active) call warn_photoelectron_source_mismatch(cfg, photo_idx)
  call validate_zhao_wall_gauge_config(cfg, periodic2_split_explicit)
  if (cfg%surface_current%outflow_refresh_batches > 0_i32 .and. &
      cfg%surface_current%fixed_reservoir_closure /= 'rarefaction' .and. &
      cfg%surface_current%fixed_reservoir_closure /= 'diurnal' .and. &
      cfg%surface_current%fixed_reservoir_closure /= 'field_line' .and. &
      .not. (photoelectron_active .or. secondary_active .or. cfg%surface_current%include_reflected_electrons)) then
    error stop 'sheath.coupling.outflow_refresh_batches requires a surface-emitted electron group '// &
      'or sheath.coupling.include_reflected_electrons.'
  end if
  if (cfg%surface_current%has_include_reflected_electrons .and. cfg%surface_current%include_reflected_electrons .and. &
      cfg%surface_current%outflow_refresh_batches <= 0_i32) then
    error stop 'sheath.coupling.include_reflected_electrons requires sheath.coupling.outflow_refresh_batches > 0.'
  end if
  end procedure validate_surface_current_model_config

  !> 下端境界モデルとの組合せと sheath.closure の値を検査し、外部シースの closure（Zhao モデルまたは固定入射モデル）を
  !! 選んだかを返す。選ばなかったモデル専用の設定は既定値のままであることを確かめる。
  logical function outer_sheath_selected(cfg) result(selected)
    type(app_config), intent(in) :: cfg
    character(len=:), allocatable :: model
    logical :: zhao_settings, fixed_settings

    model = trim(lower_ascii(cfg%surface_current%model))
    if (trim(cfg%periodic2%lower_boundary_model) == 'e_top_from_sheath' .and. .not. outer_sheath_model(model)) then
      call stop_config_error('e_top_from_sheath requires sheath.closure="zero_current" or "fixed_reservoir".')
    end if
    if (outer_sheath_model(model) .and. cfg%periodic2%upper_fourier_switch == 'off') then
      write (error_unit, '(a)') 'WARNING: an outer sheath closure with upper Fourier switch off may retain k/=0 errors near H.'
    end if
    zhao_settings = trim(lower_ascii(cfg%surface_current%zhao_branch)) /= 'auto' .or. &
                    cfg%surface_current%zhao_upstream_band_tolerance /= 0.0_dp .or. &
                    cfg%surface_current%zhao_upstream_field_floor_v_m /= 0.0_dp .or. &
                    cfg%surface_current%zhao_ion_pressure_factor /= 1.0_dp
    fixed_settings = len_trim(cfg%surface_current%fixed_reservoir_closure) > 0 .or. &
                     cfg%surface_current%fixed_reservoir_height_m /= 0.0_dp .or. &
                     trim(cfg%surface_current%fixed_reservoir_branch) /= 'auto' .or. &
                     has_field_line_settings(cfg)
    select case (model)
    case ('none')
      if (cfg%surface_current%outflow_refresh_batches /= 0_i32) then
        error stop 'sheath.coupling.outflow_refresh_batches requires sheath.closure="zero_current" or "fixed_reservoir".'
      end if
      if (cfg%surface_current%has_include_reflected_electrons) then
        error stop 'sheath.coupling.include_reflected_electrons requires sheath.closure="zero_current" or "fixed_reservoir".'
      end if
      if (cfg%surface_current%zhao_upstream_band_tolerance /= 0.0_dp) then
        error stop 'sheath.zhao.upstream_band_tolerance requires sheath.closure="zero_current".'
      end if
      if (cfg%surface_current%zhao_upstream_field_floor_v_m /= 0.0_dp) then
        error stop 'sheath.zhao.upstream_field_floor_v_m requires sheath.closure="zero_current".'
      end if
      if (cfg%surface_current%zhao_ion_pressure_factor /= 1.0_dp) then
        error stop 'sheath.zhao.ion_pressure_factor requires sheath.closure="zero_current".'
      end if
      if (fixed_settings) error stop 'sheath.fixed_reservoir requires sheath.closure="fixed_reservoir".'
      selected = .false.
      return
    case ('zhao_stationary')
      if (fixed_settings) error stop 'sheath.fixed_reservoir requires sheath.closure="fixed_reservoir".'
      selected = .true.
    case ('fixed_reservoir')
      if (zhao_settings) error stop 'sheath.zhao requires sheath.closure="zero_current".'
      selected = .true.
    case default
      error stop 'sheath.closure must be "none", "zero_current" or "fixed_reservoir".'
    end select
  end function outer_sheath_selected

  !> 固定入射モデルと横流れモデルの閉じ方・高さ・枝を検査する。希薄波・日周・磁力線モデルでは放出源ゼロも許す。
  subroutine validate_fixed_reservoir_inputs(cfg, photoelectron_active)
    type(app_config), intent(in) :: cfg
    logical, intent(in) :: photoelectron_active
    character(len=:), allocatable :: branch
    real(dp) :: cone_rad, s, sin_alpha, contact_elev_deg

    if (.not. photoelectron_active .and. cfg%surface_current%fixed_reservoir_closure /= 'rarefaction' .and. &
        cfg%surface_current%fixed_reservoir_closure /= 'diurnal' .and. &
        cfg%surface_current%fixed_reservoir_closure /= 'field_line') then
      error stop 'sheath.closure="fixed_reservoir" requires photoelectrons (sheath.photoelectrons.source_scale > 0): '// &
        'the fixed-reservoir solver needs a positive emitted source.'
    end if
    if (trim(cfg%surface_current%fixed_reservoir_closure) /= 'field_line' .and. has_field_line_settings(cfg)) then
      error stop 'sheath.fixed_reservoir field-line settings apply only to closure="field_line".'
    end if
    branch = trim(cfg%surface_current%fixed_reservoir_branch)
    select case (trim(cfg%surface_current%fixed_reservoir_closure))
    case ('finite_column')
      if (.not. ieee_is_finite(cfg%surface_current%fixed_reservoir_height_m) .or. &
          cfg%surface_current%fixed_reservoir_height_m <= 0.0_dp) then
        error stop 'sheath.fixed_reservoir.closure="finite_column" requires a finite sheath.fixed_reservoir.height_m > 0.'
      end if
      select case (branch)
      case ('auto', 'a', 'b', 'c')
        continue
      case default
        error stop 'sheath.fixed_reservoir.branch must be "auto", "a", "b" or "c" for closure="finite_column".'
      end select
    case ('presheath')
      if (cfg%surface_current%fixed_reservoir_height_m /= 0.0_dp) then
        error stop 'sheath.fixed_reservoir.height_m applies only to closure="finite_column".'
      end if
      select case (branch)
      case ('auto', 'a', 'b_out', 'b_nw', 'c')
        continue
      case default
        error stop 'sheath.fixed_reservoir.branch must be "auto", "a", "b_out", "b_nw" or "c" for closure="presheath".'
      end select
    case ('rarefaction', 'diurnal')
      if (cfg%surface_current%fixed_reservoir_height_m /= 0.0_dp) &
        error stop 'sheath.fixed_reservoir.height_m applies only to closure="finite_column".'
      if (branch /= 'auto' .and. branch /= 'c') &
        error stop 'rarefaction and diurnal require sheath.fixed_reservoir.branch="auto" or "c".'
      ! A moving night boundary must rotate the wind and switch off the same PE species as the closure.
      if (cfg%sun%model == 'diurnal') then
        if (.not. cfg%sun%couple_sheath) error stop 'A moving rarefaction or diurnal sheath needs particles.sun.couple_sheath.'
        if (photoelectron_active .and. .not. any(cfg%sun%photo_species == cfg%surface_current%photoelectron_species)) &
          error stop 'Include the sheath photoelectron species in particles.sun.photo_species.'
        if (.not. any(cfg%sun%wind_species == cfg%surface_current%ion_species)) &
          error stop 'Include the sheath ion species in particles.sun.wind_species.'
      end if
    case ('field_line')
      if (cfg%surface_current%fixed_reservoir_height_m /= 0.0_dp) then
        error stop 'sheath.fixed_reservoir.height_m applies only to closure="finite_column".'
      end if
      select case (branch)
      case ('auto', 'a', 'c')
        continue
      case default
        error stop 'sheath.fixed_reservoir.branch must be "auto", "a" or "c" for closure="field_line".'
      end select
      if (.not. photoelectron_active .and. cfg%sun%model /= 'diurnal' .and. branch == 'a') then
        error stop 'sheath.fixed_reservoir.closure="field_line" with source_scale=0 requires branch="auto" or "c".'
      end if
      if (.not. ieee_is_finite(cfg%surface_current%imf_cone_angle_deg) .or. &
          cfg%surface_current%imf_cone_angle_deg < 5.0_dp .or. cfg%surface_current%imf_cone_angle_deg > 90.0_dp) then
        error stop 'sheath.fixed_reservoir.imf_cone_angle_deg must be finite and within [5, 90] deg.'
      end if
      if (cfg%surface_current%field_line_side /= -1_i32 .and. cfg%surface_current%field_line_side /= 1_i32) then
        error stop 'sheath.fixed_reservoir.field_line_side must be -1 or 1.'
      end if
      if (.not. ieee_is_finite(cfg%surface_current%field_line_radius_m) .or. &
          cfg%surface_current%field_line_radius_m <= 0.0_dp) then
        error stop 'sheath.fixed_reservoir.field_line_radius_m must be finite and > 0.'
      end if
      select case (trim(cfg%surface_current%field_line_transition))
      case ('poisson', 'curvature')
        continue
      case default
        error stop 'sheath.fixed_reservoir.field_line_transition must be "poisson" or "curvature".'
      end select
      if (cfg%surface_current%has_field_line_x_r) then
        if (.not. ieee_is_finite(cfg%surface_current%field_line_x_r) .or. &
            abs(cfg%surface_current%field_line_x_r) >= 1.0_dp) then
          error stop 'sheath.fixed_reservoir.field_line_x_r must be finite and strictly within (-1, 1).'
        end if
      end if
      if (cfg%sun%model == 'diurnal') then
        if (.not. cfg%sun%couple_sheath) error stop 'A moving field_line sheath needs particles.sun.couple_sheath.'
        if (photoelectron_active .and. .not. any(cfg%sun%photo_species == cfg%surface_current%photoelectron_species)) &
          error stop 'Include the sheath photoelectron species in particles.sun.photo_species.'
        if (.not. any(cfg%sun%wind_species == cfg%surface_current%ion_species)) &
          error stop 'Include the sheath ion species in particles.sun.wind_species.'
      else if (cfg%surface_current%has_field_line_x_r) then
        cone_rad = cfg%surface_current%imf_cone_angle_deg*pi/180.0_dp
        s = sqrt((1.0_dp - cfg%surface_current%field_line_x_r)*(1.0_dp + cfg%surface_current%field_line_x_r))
        sin_alpha = -(cfg%surface_current%field_line_x_r*sin(cone_rad) + &
                      real(cfg%surface_current%field_line_side, dp)*s*cos(cone_rad))
        if (photoelectron_active .and. sin_alpha <= 0.0_dp) then
          error stop 'sheath.fixed_reservoir.closure="field_line" contact is on the dark side; '// &
            'set sheath.photoelectrons.source_scale=0.'
        end if
        if (photoelectron_active) then
          contact_elev_deg = asin(max(-1.0_dp, min(1.0_dp, sin_alpha)))*180.0_dp/pi
          if (abs(contact_elev_deg - cfg%surface_current%solar_elevation_deg) > 1.0_dp) then
            write (error_unit, '(a,f6.1,a,f6.1,a)') &
              'WARNING: field_line contact solar elevation ', contact_elev_deg, &
              ' deg differs from sheath.photoelectrons.solar_elevation_deg ', cfg%surface_current%solar_elevation_deg, &
              ' deg; field_line uses the contact geometry illumination.'
            flush (error_unit)
          end if
        end if
      else if (.not. photoelectron_active) then
        error stop 'sheath.fixed_reservoir.closure="field_line" with source_scale=0 requires '// &
          'sheath.fixed_reservoir.field_line_x_r (or particles.sun.model="diurnal").'
      else if (cfg%surface_current%field_line_side == 1_i32 .and. &
               cfg%surface_current%solar_elevation_deg >= cfg%surface_current%imf_cone_angle_deg) then
        error stop 'sheath.fixed_reservoir.field_line_side=1 requires solar_elevation_deg < imf_cone_angle_deg; '// &
          'use field_line_side=-1 or specify field_line_x_r.'
      else if (cfg%surface_current%field_line_side == -1_i32 .and. &
               cfg%surface_current%solar_elevation_deg + cfg%surface_current%imf_cone_angle_deg >= 180.0_dp) then
        error stop 'sheath.fixed_reservoir.closure="field_line" requires |field_line_x_r| < 1 '// &
          '(avoid the subsolar tangent at imf_cone_angle_deg=90, solar_elevation_deg=90).'
      end if
    case ('crossflow')
      ! 横流れモデルの面の条件は内層だけで決まり、高さも幾何も入力に取らない。
      if (cfg%surface_current%fixed_reservoir_height_m /= 0.0_dp) then
        error stop 'sheath.fixed_reservoir.height_m applies only to closure="finite_column".'
      end if
      select case (branch)
      case ('auto', 'a', 'b', 'c')
        continue
      case default
        error stop 'sheath.fixed_reservoir.branch must be "auto", "a", "b" or "c" for closure="crossflow".'
      end select
    case ('crossflow_linear')
      if (cfg%surface_current%fixed_reservoir_height_m /= 0.0_dp) then
        error stop 'sheath.fixed_reservoir.height_m applies only to closure="finite_column".'
      end if
      ! 端の条件を線形にした解には、面が最高点で端が最低点の B がない。
      select case (branch)
      case ('auto', 'a', 'c')
        continue
      case default
        error stop 'sheath.fixed_reservoir.branch must be "auto", "a" or "c" for closure="crossflow_linear".'
      end select
    case ('')
      error stop 'sheath.closure="fixed_reservoir" requires sheath.fixed_reservoir.closure '// &
        '("crossflow", "crossflow_linear", "rarefaction", "diurnal", "field_line", "presheath" or "finite_column").'
    case default
      error stop 'sheath.fixed_reservoir.closure must be "crossflow", "crossflow_linear", "rarefaction", '// &
        '"diurnal", "field_line", "presheath" or "finite_column".'
    end select
  end subroutine validate_fixed_reservoir_inputs

  pure logical function has_field_line_settings(cfg) result(present)
    type(app_config), intent(in) :: cfg

    present = cfg%surface_current%has_imf_cone_angle_deg .or. &
              cfg%surface_current%has_field_line_x_r .or. &
              cfg%surface_current%has_field_line_side .or. &
              cfg%surface_current%has_field_line_radius_m .or. &
              cfg%surface_current%has_field_line_transition .or. &
              cfg%surface_current%has_field_line_gyro_escape
  end function has_field_line_settings

  !> モデルによらない表面電流設定の値域を検査する。
  subroutine validate_surface_current_ranges(cfg)
    type(app_config), intent(in) :: cfg

    if (cfg%surface_current%outflow_refresh_batches < 0_i32) then
      error stop 'sheath.coupling.outflow_refresh_batches must be >= 0.'
    end if
    if (.not. (cfg%surface_current%zhao_upstream_band_tolerance >= 0.0_dp .and. &
               cfg%surface_current%zhao_upstream_band_tolerance < 1.0_dp)) then
      error stop 'sheath.zhao.upstream_band_tolerance must be >= 0 and < 1.'
    end if
    if (.not. (cfg%surface_current%zhao_upstream_field_floor_v_m >= 0.0_dp) .or. &
        .not. ieee_is_finite(cfg%surface_current%zhao_upstream_field_floor_v_m)) then
      error stop 'sheath.zhao.upstream_field_floor_v_m must be finite and >= 0.'
    end if
    if (.not. (cfg%surface_current%zhao_ion_pressure_factor > 0.0_dp) .or. &
        .not. ieee_is_finite(cfg%surface_current%zhao_ion_pressure_factor)) then
      error stop 'sheath.zhao.ion_pressure_factor must be finite and > 0.'
    end if
  end subroutine validate_surface_current_ranges

  !> Zhao の外部根が成立する場の条件と、光電子・参照面積の入力を検査する。
  subroutine validate_zhao_model_inputs(cfg, photoelectron_active, secondary_active)
    type(app_config), intent(in) :: cfg
    logical, intent(out) :: photoelectron_active, secondary_active

    if (any(cfg%sim%b0 /= 0.0_dp)) then
      error stop 'The outer sheath closure requires fields.external.magnetic_t=[0,0,0] for its unmagnetized sheath.'
    end if
    if (cfg%boundary_contract%inflow_map /= external_inflow_none) then
      error stop 'The outer sheath kinetic inflow cannot be combined with the generic reservoir potential model.'
    end if
    if (.not. ieee_is_finite(cfg%surface_current%photoelectron_source_scale) .or. &
        cfg%surface_current%photoelectron_source_scale < 0.0_dp) then
      error stop 'sheath.photoelectrons.source_scale must be finite and >= 0.'
    end if
    photoelectron_active = cfg%surface_current%photoelectron_source_scale > 0.0_dp
    secondary_active = len_trim(cfg%surface_current%secondary_electron_species) > 0
    if (.not. photoelectron_active .and. &
        trim(lower_ascii(cfg%surface_current%zhao_branch)) /= 'auto' .and. &
        trim(lower_ascii(cfg%surface_current%zhao_branch)) /= 'c') then
      error stop 'sheath.photoelectrons.source_scale=0 requires sheath.zhao.branch="auto" or "c".'
    end if
    if (photoelectron_active) then
      if (.not. ieee_is_finite(cfg%surface_current%solar_elevation_deg) .or. &
          cfg%surface_current%solar_elevation_deg <= 0.0_dp .or. cfg%surface_current%solar_elevation_deg > 90.0_dp) then
        error stop 'sheath.photoelectrons.solar_elevation_deg must satisfy 0 < elevation <= 90.'
      end if
      if (.not. ieee_is_finite(cfg%surface_current%photoelectron_ref_density_m3) .or. &
          cfg%surface_current%photoelectron_ref_density_m3 <= 0.0_dp) then
        error stop 'sheath.photoelectrons.ref_density_m3 must be finite and > 0.'
      end if
    else if (len_trim(cfg%surface_current%photoelectron_species) > 0 .or. &
             cfg%surface_current%solar_elevation_deg /= 0.0_dp .or. &
             cfg%surface_current%photoelectron_ref_density_m3 /= 0.0_dp) then
      error stop 'sheath.photoelectrons.source_scale=0 requires omitting all photoelectron-specific sheath settings.'
    end if
    if (.not. cfg%surface_current%has_reference_area_m2 .and. &
        (.not. cfg%sim%use_box .or. any(cfg%sim%box_max(1:2) <= cfg%sim%box_min(1:2)))) then
      error stop 'sheath requires sheath.reference_area_m2 or a finite x-y domain area.'
    end if

  end subroutine validate_zhao_model_inputs

  !> 電子・イオン・光電子・二次電子の種参照を index へ解決し、それぞれの電荷・質量・粒子源の役割を検査する。
  subroutine resolve_zhao_species_roles(cfg, photoelectron_active, secondary_active, electron_idx, ion_idx, photo_idx)
    type(app_config), intent(in) :: cfg
    logical, intent(in) :: photoelectron_active, secondary_active
    integer, intent(out) :: electron_idx, ion_idx, photo_idx
    integer :: secondary_idx
    integer(i32) :: effective_boundary_low(3), effective_boundary_high(3)

    electron_idx = find_species_index(cfg, cfg%surface_current%electron_species)
    ion_idx = find_species_index(cfg, cfg%surface_current%ion_species)
    photo_idx = 0
    if (photoelectron_active) photo_idx = find_species_index(cfg, cfg%surface_current%photoelectron_species)
    if (electron_idx == ion_idx .or. &
        (photoelectron_active .and. (electron_idx == photo_idx .or. ion_idx == photo_idx))) then
      error stop 'sheath species references must be distinct.'
    end if
    call validate_automatic_current_species(cfg, electron_idx, 'electron')
    call validate_automatic_current_species(cfg, ion_idx, 'ion')
    if (photoelectron_active) call validate_automatic_current_species(cfg, photo_idx, 'photoelectron')
    if (cfg%particle_species(electron_idx)%q_particle >= 0.0_dp .or. &
        cfg%particle_species(ion_idx)%q_particle <= 0.0_dp) then
      error stop 'sheath current species must be negative electron and positive ion.'
    end if
    if (abs(abs(cfg%particle_species(electron_idx)%q_particle) - qe) > 1.0e-6_dp*qe .or. &
        abs(abs(cfg%particle_species(ion_idx)%q_particle) - qe) > 1.0e-6_dp*qe) then
      error stop 'The outer sheath closure currently requires singly charged electron and ion species.'
    end if
    if (photoelectron_active) then
      if (cfg%particle_species(photo_idx)%q_particle >= 0.0_dp) then
        error stop 'sheath photoelectron species must have negative charge.'
      end if
      if (abs(abs(cfg%particle_species(photo_idx)%q_particle) - qe) > 1.0e-6_dp*qe) then
        error stop 'The outer sheath closure currently requires singly charged photoelectrons.'
      end if
      if (abs(cfg%particle_species(photo_idx)%m_particle - cfg%particle_species(electron_idx)%m_particle) > &
          1.0e-6_dp*cfg%particle_species(electron_idx)%m_particle) then
        error stop 'The outer sheath closure requires matching ambient-electron and photoelectron masses.'
      end if
      if (trim(cfg%particle_species(photo_idx)%source_mode) /= 'photo_raycast' .or. &
          .not. cfg%particle_species(photo_idx)%deposit_opposite_charge_on_emit) then
        error stop 'sheath photoelectron current requires photo_raycast with opposite-charge emission deposit.'
      end if
    end if
    if (secondary_active) then
      secondary_idx = find_species_index(cfg, cfg%surface_current%secondary_electron_species)
      if (trim(cfg%particle_species(secondary_idx)%source_mode) /= 'secondary_emission' .or. &
          abs(cfg%particle_species(secondary_idx)%q_particle + qe) > 1.0e-6_dp*qe .or. &
          abs(cfg%particle_species(secondary_idx)%m_particle - cfg%particle_species(electron_idx)%m_particle) > &
          1.0e-6_dp*cfg%particle_species(electron_idx)%m_particle) then
        call stop_config_error('sheath secondary_electron requires a secondary_emission species '// &
                               'with charge -e and ambient electron mass.')
      end if
      call resolve_particle_boundaries(cfg%sim, cfg%particle_boundary_low, cfg%particle_boundary_high, &
                                       cfg%particle_species(secondary_idx), effective_boundary_low, effective_boundary_high)
      if (effective_boundary_high(3) /= bc_open) then
        call stop_config_error('sheath secondary-electron kinetic closure requires an open z-high particle boundary.')
      end if
    end if
  end subroutine resolve_zhao_species_roles

  !> 電子・イオンの z-high reservoir 流入と、各種の z-high 粒子境界が開いていることを検査する。
  subroutine validate_zhao_inflow_boundaries(cfg, photoelectron_active, electron_idx, ion_idx, photo_idx)
    type(app_config), intent(in) :: cfg
    logical, intent(in) :: photoelectron_active
    integer, intent(in) :: electron_idx, ion_idx, photo_idx
    integer(i32) :: effective_boundary_low(3), effective_boundary_high(3)

    ! 壁・法線の実行時表現は bem_irradiation_cell_contract。ここは製品の接続面を制限する preflight 規則。
    if (.not. is_z_high_reservoir(cfg%particle_species(electron_idx)) .or. &
        .not. is_z_high_reservoir(cfg%particle_species(ion_idx))) then
      error stop 'sheath ambient electron and ion species require z-high reservoir inflow.'
    end if
    if (photoelectron_active) then
      if (trim(lower_ascii(cfg%particle_species(photo_idx)%inject_face)) /= 'z_high') then
        error stop species_config_path(photo_idx)//'.source.inject_face must be "z_high" for sheath photoelectrons.'
      end if
    end if
    call resolve_particle_boundaries( &
      cfg%sim, cfg%particle_boundary_low, cfg%particle_boundary_high, cfg%particle_species(electron_idx), &
      effective_boundary_low, effective_boundary_high &
      )
    if (effective_boundary_high(3) /= bc_open) then
      error stop 'sheath ambient-electron kinetic closure requires an open z-high particle boundary.'
    end if
    call resolve_particle_boundaries( &
      cfg%sim, cfg%particle_boundary_low, cfg%particle_boundary_high, cfg%particle_species(ion_idx), &
      effective_boundary_low, effective_boundary_high &
      )
    if (effective_boundary_high(3) /= bc_open) then
      error stop 'sheath ion kinetic closure requires an open z-high particle boundary.'
    end if
    if (photoelectron_active) then
      call resolve_particle_boundaries( &
        cfg%sim, cfg%particle_boundary_low, cfg%particle_boundary_high, cfg%particle_species(photo_idx), &
        effective_boundary_low, effective_boundary_high &
        )
      if (effective_boundary_high(3) /= bc_open) then
        error stop 'sheath photoelectron kinetic closure requires an open z-high particle boundary.'
      end if
    end if
  end subroutine validate_zhao_inflow_boundaries

  !> 流入ドリフト・密度・温度とイオン入口の超音速条件を検査する。
  subroutine validate_zhao_species_physics(cfg, photoelectron_active, fixed_reservoir, electron_idx, ion_idx, photo_idx)
    type(app_config), intent(in) :: cfg
    logical, intent(in) :: photoelectron_active, fixed_reservoir
    integer, intent(in) :: electron_idx, ion_idx, photo_idx
    real(dp) :: electron_temperature, ion_temperature, ion_entry_energy_ev, ion_pressure_energy_ev, ion_entry_speed

    logical :: signed_wind

    signed_wind = fixed_reservoir .and. (cfg%surface_current%fixed_reservoir_closure == 'rarefaction' .or. &
                                         cfg%surface_current%fixed_reservoir_closure == 'diurnal' .or. &
                                         cfg%surface_current%fixed_reservoir_closure == 'field_line')
    if (.not. signed_wind .and. (-cfg%particle_species(electron_idx)%drift_velocity(3) < 0.0_dp .or. &
                                 -cfg%particle_species(ion_idx)%drift_velocity(3) <= 0.0_dp)) then
      error stop 'sheath ambient species require nonnegative electron and positive ion inward drift at z-high.'
    end if
    if (cfg%particle_species(ion_idx)%number_density_m3 <= 0.0_dp) then
      error stop 'sheath ion species requires a positive number density.'
    end if
    if (fixed_reservoir) then
      ! 固定入射モデルは電子の密度をそのまま遠方の電子分布に使う。外側領域付きの閉じ方は遠方の準中性を要る
      ! （sheath-model の許容差は相対 1e-10）。有限箱の上端は非中性でもよい。
      if (cfg%particle_species(electron_idx)%number_density_m3 <= 0.0_dp) then
        error stop 'sheath.closure="fixed_reservoir" requires a positive electron number density.'
      end if
      if ((cfg%surface_current%fixed_reservoir_closure == 'presheath' .or. &
           cfg%surface_current%fixed_reservoir_closure == 'rarefaction') .and. &
          abs(cfg%particle_species(electron_idx)%number_density_m3 - &
              cfg%particle_species(ion_idx)%number_density_m3) > &
          1.0e-10_dp*cfg%particle_species(ion_idx)%number_density_m3) then
        error stop 'sheath.fixed_reservoir '//trim(cfg%surface_current%fixed_reservoir_closure)// &
          ' requires equal electron and ion number densities '// &
          '(a quasi-neutral far reservoir).'
      end if
      select case (trim(cfg%surface_current%fixed_reservoir_closure))
      case ('crossflow', 'crossflow_linear', 'diurnal')
        call validate_crossflow_wind(cfg, electron_idx, ion_idx)
      case ('field_line')
        call validate_field_line_wind(cfg, electron_idx, ion_idx)
      end select
    else if (abs(cfg%particle_species(electron_idx)%number_density_m3 - &
                 cfg%particle_species(ion_idx)%number_density_m3) > &
             1.0e-9_dp*cfg%particle_species(ion_idx)%number_density_m3) then
      ! 電子とイオンのnumber densityは同じ無限遠の太陽風密度を表す。注入する電子の密度は外部根が決める。
      error stop 'Zhao ambient electron and ion species must share the solar-wind number density; '// &
        'the injected electron reservoir density is derived from the Zhao root.'
    end if
    electron_temperature = cfg%particle_species(electron_idx)%temperature_k
    ion_temperature = cfg%particle_species(ion_idx)%temperature_k
    if (cfg%particle_species(ion_idx)%has_kappa) then
      error stop 'sheath ion species does not support distribution.kappa.'
    end if
    if (cfg%particle_species(electron_idx)%has_kappa) then
      if (.not. fixed_reservoir) then
        error stop 'sheath.closure="zero_current" requires Maxwellian ambient electrons (omit distribution.kappa).'
      end if
      if (cfg%surface_current%fixed_reservoir_closure == 'field_line') then
        error stop 'sheath.fixed_reservoir.closure="field_line" requires Maxwellian ambient electrons (omit distribution.kappa).'
      end if
      if ((cfg%surface_current%fixed_reservoir_closure == 'finite_column' .or. &
           cfg%surface_current%fixed_reservoir_closure == 'presheath') .and. &
          cfg%particle_species(electron_idx)%drift_velocity(3) /= 0.0_dp) then
        error stop 'sheath.fixed_reservoir '//trim(cfg%surface_current%fixed_reservoir_closure)// &
          ' with distribution.kappa requires zero normal electron drift.'
      end if
    end if
    if (electron_temperature <= 0.0_dp) then
      error stop 'sheath electron temperature must be positive.'
    end if
    if (photoelectron_active) then
      if (cfg%particle_species(photo_idx)%temperature_k <= 0.0_dp) then
        error stop 'sheath photoelectron temperature must be positive.'
      end if
    end if
    ! 外部根のイオン流体 (Sana & Mishra 2026) は、入口が音速より速い場合だけ上流へ接続する。
    ion_entry_speed = cfg%particle_species(ion_idx)%drift_velocity(3)
    if (sun_drives_species(cfg%sun, cfg%sun%wind_species_idx, ion_idx)) then
      ! 日周では入口速度が |v| sin(太陽高度) で動くので、run 開始時に保証する最低高度で確かめる。
      ion_entry_speed = norm2(cfg%particle_species(ion_idx)%drift_velocity)*sin(cfg%sun%min_elevation_deg*pi/180.0_dp)
    end if
    ion_entry_energy_ev = 0.5_dp*cfg%particle_species(ion_idx)%m_particle*ion_entry_speed**2/qe
    ion_pressure_energy_ev = cfg%surface_current%zhao_ion_pressure_factor*ion_temperature*k_boltzmann/qe
    if (.not. ieee_is_finite(ion_temperature) .or. ion_temperature < 0.0_dp) then
      error stop 'sheath ion temperature must be finite and nonnegative.'
    end if
    if (.not. signed_wind .and. .not. (2.0_dp*ion_entry_energy_ev > ion_pressure_energy_ev)) then
      error stop 'sheath ion entry must be supersonic: m_i u_z^2/e must exceed sheath.zhao.ion_pressure_factor*T_i '// &
        '(with particles.sun.model="diurnal", at particles.sun.min_elevation_deg).'
    end if
  end subroutine validate_zhao_species_physics

  !> 横流れモデルの遠方の風は中性で電流を運ばない。sheath-model と同じ式と許容差（相対 1e-12）で、電子とイオンの
  !! 数密度と、z-high から入る法線方向の粒子束が等しいことを確かめる。日周では太陽が wind_species の drift を
  !! -|v| s に揃えて動かすので、電子とイオンの両方を動かし（片方だけでは法線成分がずれる）、速さ |v| で比べる。
  subroutine validate_crossflow_wind(cfg, electron_idx, ion_idx)
    type(app_config), intent(in) :: cfg
    integer, intent(in) :: electron_idx, ion_idx
    real(dp), parameter :: tolerance = 1.0e-12_dp
    real(dp) :: electron_speed, ion_speed
    logical :: electron_driven, ion_driven

    associate (electron => cfg%particle_species(electron_idx), ion => cfg%particle_species(ion_idx))
      if (abs(electron%number_density_m3 - ion%number_density_m3) > tolerance*ion%number_density_m3) then
        error stop 'sheath.fixed_reservoir.closure="crossflow", "crossflow_linear" or "diurnal" require equal electron and ion '// &
          'number densities (a neutral wind).'
      end if
      electron_driven = sun_drives_species(cfg%sun, cfg%sun%wind_species_idx, electron_idx)
      ion_driven = sun_drives_species(cfg%sun, cfg%sun%wind_species_idx, ion_idx)
      if (electron_driven .neqv. ion_driven) then
        error stop 'The crossflow and diurnal closures with particles.sun.model="diurnal" '// &
          'require both the electron and the ion species in particles.sun.wind_species, or neither.'
      end if
      if (ion_driven) then
        electron_speed = norm2(electron%drift_velocity)
        ion_speed = norm2(ion%drift_velocity)
      else
        electron_speed = -electron%drift_velocity(3)
        ion_speed = -ion%drift_velocity(3)
      end if
      if (abs(electron%number_density_m3*electron_speed - ion%number_density_m3*ion_speed) > &
          tolerance*ion%number_density_m3*abs(ion_speed)) then
        error stop 'sheath.fixed_reservoir.closure="crossflow", "crossflow_linear" or "diurnal" require equal electron and ion '// &
          'drift toward z-high (a wind without current).'
      end if
    end associate
  end subroutine validate_crossflow_wind

  !> 磁力線移流モデルの遠方の風は中性・無電流で、IMF に垂直な風速 U sin(theta_B) が音速 c_s を超える必要がある。
  subroutine validate_field_line_wind(cfg, electron_idx, ion_idx)
    type(app_config), intent(in) :: cfg
    integer, intent(in) :: electron_idx, ion_idx
    real(dp), parameter :: tolerance = 1.0e-12_dp
    real(dp) :: electron_speed, ion_speed, c_perp, cs
    logical :: electron_driven, ion_driven

    associate (electron => cfg%particle_species(electron_idx), ion => cfg%particle_species(ion_idx))
      if (abs(electron%number_density_m3 - ion%number_density_m3) > tolerance*ion%number_density_m3) then
        error stop 'sheath.fixed_reservoir.closure="field_line" requires equal electron and ion '// &
          'number densities (a neutral wind).'
      end if
      electron_driven = sun_drives_species(cfg%sun, cfg%sun%wind_species_idx, electron_idx)
      ion_driven = sun_drives_species(cfg%sun, cfg%sun%wind_species_idx, ion_idx)
      if (electron_driven .neqv. ion_driven) then
        error stop 'sheath.fixed_reservoir.closure="field_line" with particles.sun.model="diurnal" '// &
          'requires both the electron and the ion species in particles.sun.wind_species, or neither.'
      end if
      electron_speed = norm2(electron%drift_velocity)
      ion_speed = norm2(ion%drift_velocity)
      if (.not. ieee_is_finite(ion_speed) .or. ion_speed <= 0.0_dp) then
        error stop 'sheath.fixed_reservoir.closure="field_line" requires a positive solar-wind speed.'
      end if
      if (abs(electron_speed - ion_speed) > tolerance*ion_speed) then
        error stop 'sheath.fixed_reservoir.closure="field_line" requires equal electron and ion '// &
          'solar-wind speeds (a wind without current).'
      end if
      c_perp = ion_speed*sin(cfg%surface_current%imf_cone_angle_deg*pi/180.0_dp)
      cs = sqrt(k_boltzmann*electron%temperature_k/ion%m_particle)
      if (.not. (c_perp > cs)) then
        error stop 'sheath.fixed_reservoir.closure="field_line" requires supersonic perpendicular wind '// &
          '(U sin(imf_cone_angle_deg) > sqrt(e T_e / m_i)).'
      end if
    end associate
  end subroutine validate_field_line_wind

  !> 表面放出の生の束と照射幾何が、外部シースへ渡す放出源 $e\,s\,n_{ref}\sin\alpha\,v_{th}/(2\sqrt\pi)$ と
  !! 一致しないときに警告する。固定電流の倍率が差を吸収するので停止はしない。
  !! `emit_current_density_a_m2` はレイ垂直面基準なので、表面放出の面密度は ray 仰角の sin を掛けた値になる。
  subroutine warn_photoelectron_source_mismatch(cfg, photo_idx)
    type(app_config), intent(in) :: cfg
    integer, intent(in) :: photo_idx
    real(dp), parameter :: current_tolerance = 0.05_dp, elevation_tolerance_deg = 1.0_dp
    real(dp) :: ray(3), ray_norm, ray_sin, ray_elevation_deg, thermal_speed, outer_current, surface_current
    logical :: sun_coupled

    ! 日周で光線と外部根の太陽高度が同じ太陽に従うなら、設定の静的な光線と高度は参照値にすぎない。
    ! 両方の束が sin(高度) で動くので、法線入射の値だけを比べ、高度のずれは警告しない。
    sun_coupled = sun_drives_species(cfg%sun, cfg%sun%photo_species_idx, photo_idx) .and. cfg%sun%couple_sheath
    ray = cfg%particle_species(photo_idx)%ray_direction
    ray_norm = sqrt(sum(ray*ray))
    if (sun_coupled) then
      ray_sin = sin(cfg%surface_current%solar_elevation_deg*pi/180.0_dp)
    else if (.not. ieee_is_finite(ray_norm) .or. ray_norm <= 0.0_dp) then
      ! 省略時は inject_face の内向き法線（垂直入射）が validate 段で入る。
      ray_sin = 1.0_dp
    else
      ray_sin = abs(ray(3))/ray_norm
    end if
    ray_elevation_deg = asin(min(1.0_dp, ray_sin))*180.0_dp/pi
    thermal_speed = sqrt(2.0_dp*k_boltzmann*cfg%particle_species(photo_idx)%temperature_k/ &
                         cfg%particle_species(photo_idx)%m_particle)
    outer_current = qe*cfg%surface_current%photoelectron_source_scale*cfg%surface_current%photoelectron_ref_density_m3* &
                    sin(cfg%surface_current%solar_elevation_deg*pi/180.0_dp)*thermal_speed/(2.0_dp*sqrt(pi))
    surface_current = cfg%particle_species(photo_idx)%emit_current_density_a_m2*ray_sin
    if (.not. all(ieee_is_finite([outer_current, surface_current])) .or. outer_current <= 0.0_dp) return
    if (abs(surface_current - outer_current) > current_tolerance*outer_current) then
      write (error_unit, '(a,es12.4,a,es12.4,a)') &
        'WARNING: photo_raycast surface emission ', surface_current, &
        ' A/m^2 ('//species_config_path(photo_idx)// &
        '.source.emit_current_density_a_m2 x sin of the ray elevation) differs from the outer sheath photoelectron source ', &
        outer_current, ' A/m^2 (e s n_ref sin(alpha) v_th/(2 sqrt(pi))); the fixed_current emission scale absorbs '// &
        'the difference, so set '//species_config_path(photo_idx)// &
        '.source.emit_current_density_a_m2 to the normal-incidence value and the ray to the solar elevation.'
      flush (error_unit)
    end if
    if (.not. sun_coupled .and. abs(ray_elevation_deg - cfg%surface_current%solar_elevation_deg) > elevation_tolerance_deg) then
      write (error_unit, '(a,f6.1,a,f6.1,a)') &
        'WARNING: photo_raycast ray elevation ', ray_elevation_deg, &
        ' deg differs from sheath.photoelectrons.solar_elevation_deg ', cfg%surface_current%solar_elevation_deg, &
        ' deg; the illumination inside the cell and the outer photoelectron source assume different sun directions.'
      flush (error_unit)
    end if
  end subroutine warn_photoelectron_source_mismatch

  !> 外部根は上端面の水平平均電位が壁電位 phi0 であることを前提に、流入の写像と外部障壁の判定を組む。
  !! 壁と周期軸の実行時参照は bem_irradiation_cell_contract に集約する。
  !! この電位を固定できるのは、零モードを分けて持つ周期セルだけである。
  subroutine validate_zhao_wall_gauge_config(cfg, periodic2_split_explicit)
    type(app_config), intent(in) :: cfg
    logical, intent(in) :: periodic2_split_explicit
    character(len=*), parameter :: prefix = 'The outer sheath closure '
    character(len=*), parameter :: reason = &
                                   ' The z-high mean potential is tied to the outer wall potential phi0 '// &
                                   'through the periodic zero mode.'

    if (trim(lower_ascii(cfg%sim%field_bc_mode)) /= 'periodic2' .or. .not. cfg%sim%use_box) then
      error stop prefix//'requires a periodic2 [domain] box.'//reason
    end if
    if (any(cfg%sim%bc_low(1:2) /= bc_periodic) .or. any(cfg%sim%bc_high(1:2) /= bc_periodic)) then
      error stop prefix//'requires x/y periodic axes.'//reason
    end if
    if (.not. periodic2_split_explicit) then
      error stop prefix//'requires an explicit split-zero-mode [fields.periodic] table.'//reason
    end if
    select case (trim(lower_ascii(cfg%periodic2%nonzero_mode_backend)))
    case ('cached_kneq0', 'panel_spectral_reference')
      continue
    case default
      error stop prefix//'requires a split periodic2 nonzero-mode backend '// &
        '("cached_kneq0" or "panel_spectral_reference").'//reason
    end select
    if (trim(lower_ascii(cfg%periodic2%zero_mode_policy)) /= 'exclude_k0') then
      error stop prefix//'requires the split zero mode selected by fields.periodic.backend.'//reason
    end if
  end subroutine validate_zhao_wall_gauge_config

  integer function find_species_index(cfg, species_key) result(species_idx)
    type(app_config), intent(in) :: cfg
    character(len=*), intent(in) :: species_key
    integer :: idx

    species_idx = 0
    do idx = 1, cfg%n_particle_species
      if (.not. cfg%particle_species(idx)%enabled) cycle
      if (trim(cfg%particle_species(idx)%species_key) /= trim(species_key)) cycle
      species_idx = idx
      return
    end do
    call stop_config_error('sheath references an unknown or disabled species: '//trim(species_key))
  end function find_species_index

  subroutine validate_automatic_current_species(cfg, species_idx, role)
    type(app_config), intent(in) :: cfg
    integer, intent(in) :: species_idx
    character(len=*), intent(in) :: role

    if (trim(cfg%particle_species(species_idx)%surface_charge_closure) /= 'fixed_current') then
      call stop_config_error( &
        'sheath.species.'//trim(role)//' requires '//species_config_path(species_idx)//'.charging.closure="fixed_current".' &
        )
    end if
    if (cfg%particle_species(species_idx)%has_target_absorbed_current_a .or. &
        cfg%particle_species(species_idx)%has_target_emission_current_a) then
      error stop 'sheath species cannot also specify manual target currents.'
    end if
  end subroutine validate_automatic_current_species

  !> 日周の太陽がこの種の光線または drift を動かすなら真。
  pure logical function sun_drives_species(sun, driven_idx, species_idx) result(driven)
    type(sun_schedule_config), intent(in) :: sun
    integer(i32), intent(in) :: driven_idx(:)
    integer, intent(in) :: species_idx

    driven = trim(sun%model) == 'diurnal' .and. any(driven_idx == species_idx)
  end function sun_drives_species

  logical function is_z_high_reservoir(spec) result(enabled)
    type(particle_species_spec), intent(in) :: spec

    enabled = spec%boundary_inflow_high(3) == particle_inflow_reservoir
  end function is_z_high_reservoir

end submodule bem_app_config_parser_preflight_surface
