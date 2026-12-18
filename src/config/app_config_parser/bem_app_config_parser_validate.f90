!> lint 済みの設定から電場・流束・粒子重みを導出し、計算結果を検査する。
submodule(bem_app_config_parser) bem_app_config_parser_validate
  use bem_constants, only: k_boltzmann
  use bem_config_helpers, only: resolve_inward_normal, &
                                boundary_face_name, boundary_inflow_face_enabled
  implicit none
contains

  !> 時間刻み数から batch_duration を導出し、積の overflow/underflow を検査する。
  module procedure resolve_batch_duration
  real(dp) :: batch_duration

  if (sim_input%has_batch_duration .and. sim_input%has_batch_duration_step) then
    error stop 'run.batch.duration_s and run.batch.duration_steps cannot be specified together.'
  end if
  if (sim_input%has_batch_duration_step) then
    batch_duration = cfg%sim%dt*sim_input%batch_duration_step
    if (.not. ieee_is_finite(batch_duration) .or. batch_duration <= 0.0d0) then
      error stop 'run.batch.duration_steps produced invalid run.batch.duration_s.'
    end if
    cfg%sim%batch_duration = batch_duration
  end if
  end procedure resolve_batch_duration

  !> 一様外部電場の大きさ・角度を `sim%e0` へ変換する。
  module procedure resolve_external_e_field
  real(dp), parameter :: deg2rad = acos(-1.0d0)/180.0d0
  real(dp) :: phi_xy, phi_z

  if (sim_input%has_e0_vector .and. (sim_input%has_e0_abs .or. sim_input%has_e0_phi_xy_deg .or. sim_input%has_e0_phi_z_deg)) then
    error stop 'fields.external.electric_v_m cannot be combined with '// &
      'fields.external.electric_magnitude_v_m/fields.external.electric_azimuth_deg/fields.external.electric_elevation_deg.'
  end if
  if ((sim_input%has_e0_phi_xy_deg .or. sim_input%has_e0_phi_z_deg) .and. .not. sim_input%has_e0_abs) then
    error stop 'fields.external.electric_azimuth_deg/fields.external.electric_elevation_deg require '// &
      'fields.external.electric_magnitude_v_m.'
  end if
  if (sim_input%has_e0_vector) return
  if (.not. sim_input%has_e0_abs) then
    cfg%sim%e0 = [0.0d0, 0.0d0, 0.0d0]
    return
  end if

  phi_xy = sim_input%e0_phi_xy_deg*deg2rad
  phi_z = sim_input%e0_phi_z_deg*deg2rad
  cfg%sim%e0(1) = sim_input%e0_abs*cos(phi_z)*cos(phi_xy)
  cfg%sim%e0(2) = sim_input%e0_abs*cos(phi_z)*sin(phi_xy)
  cfg%sim%e0(3) = sim_input%e0_abs*sin(phi_z)
  end procedure resolve_external_e_field

  !> 有効な box 面からの総流入率を求め、粒子重みを導出する。
  module procedure resolve_boundary_inflow_weight
  type(particle_species_spec) :: spec
  real(dp) :: physical_rate, area, inward_normal(3), gamma_in
  integer :: face, e
  character(len=6) :: face_name
  real(dp) :: reference_velocity(3)

  spec = cfg%particle_species(species_idx)
  call validate_flux_driven_parameters(cfg, species_idx, spec)
  physical_rate = 0.0_dp
  do face = 1, 6
    if (.not. boundary_inflow_face_enabled(spec, face)) cycle
    call boundary_face_name(face, face_name)
    call resolve_inward_normal(face_name, inward_normal)
    area = compute_face_area_from_bounds(face_name, cfg%sim%box_min, cfg%sim%box_max)
    reference_velocity = spec%drift_velocity
    ! A receding cold wind can have zero Maxwellian flux. For the nominal sampling weight
    ! use the full incident speed, or sound speed for a stationary ion population. The
    ! sonic inlet sets the actual particle weights from the solved plane flux at runtime.
    if (cfg%surface_current%model == 'fixed_reservoir' .and. &
        (cfg%surface_current%fixed_reservoir_closure == 'diurnal' .or. &
         cfg%surface_current%fixed_reservoir_closure == 'rarefaction' .or. &
         cfg%surface_current%fixed_reservoir_closure == 'field_line') .and. &
        (spec%species_key == cfg%surface_current%ion_species .or. spec%species_key == cfg%surface_current%electron_species) &
        .and. dot_product(reference_velocity, inward_normal) <= 0.0_dp) then
      reference_velocity = norm2(spec%drift_velocity)*inward_normal
      if (spec%species_key == cfg%surface_current%ion_species .and. norm2(reference_velocity) == 0.0_dp) then
        do e = 1, cfg%n_particle_species
          if (cfg%particle_species(e)%species_key /= cfg%surface_current%electron_species) cycle
          reference_velocity = sqrt(k_boltzmann*(cfg%particle_species(e)%temperature_k + spec%temperature_k)/ &
                                    spec%m_particle)*inward_normal
        end do
      end if
    end if
    if (spec%has_kappa) then
      gamma_in = compute_inflow_flux_from_kappa( &
                 spec%number_density_m3, spec%temperature_k, spec%m_particle, spec%kappa &
                 )
    else
      gamma_in = compute_inflow_flux_from_drifting_maxwellian( &
                 spec%number_density_m3, spec%temperature_k, spec%m_particle, &
                 reference_velocity, inward_normal &
                 )
    end if
    physical_rate = physical_rate + gamma_in*area
  end do
  call resolve_flux_driven_weight(cfg, spec, physical_rate, species_idx)
  cfg%particle_species(species_idx) = spec
  end procedure resolve_boundary_inflow_weight

  !> photo_raycast の面積と正規化した入射方向を確定する。
  module procedure resolve_photo_raycast_direction
  real(dp) :: area, direction_norm, inward_dot
  real(dp) :: inward_normal(3)
  type(particle_species_spec) :: spec

  spec = cfg%particle_species(species_idx)

  area = compute_face_area_from_bounds(spec%inject_face, spec%pos_low, spec%pos_high)
  if (.not. ieee_is_finite(area) .or. area <= 0.0d0) then
    error stop 'photo_raycast opening area must be positive.'
  end if

  call resolve_inward_normal(spec%inject_face, inward_normal)
  if (spec%has_ray_direction) then
    direction_norm = sqrt(sum(spec%ray_direction*spec%ray_direction))
    if (.not. ieee_is_finite(direction_norm) .or. direction_norm <= 0.0d0) then
      error stop species_config_path(species_idx)//'.source.ray_direction norm must be > 0.'
    end if
    spec%ray_direction = spec%ray_direction/direction_norm
  else
    spec%ray_direction = inward_normal
  end if
  inward_dot = dot_product(spec%ray_direction, inward_normal)
  if (.not. ieee_is_finite(inward_dot) .or. inward_dot <= 0.0d0) then
    error stop species_config_path(species_idx)//'.source.ray_direction must point inward from '// &
      species_config_path(species_idx)//'.source.inject_face.'
  end if
  ! 放出サンプラーはバッチごとにこれらの値をそのまま使うので、検査はここだけで行う。
  if (.not. cfg%sim%use_box) error stop "photo_raycast requires a finite [domain]"
  if (cfg%sim%batch_duration <= 0.0_dp) error stop "photo_raycast requires run.batch.duration_s > 0"
  if (spec%m_particle <= 0.0_dp) error stop "particle mass [kg] must be > 0"
  if (spec%temperature_k < 0.0_dp) error stop "temperature [K] must be >= 0"

  cfg%particle_species(species_idx) = spec
  end procedure resolve_photo_raycast_direction

  subroutine validate_flux_driven_parameters(cfg, species_idx, spec)
    type(app_config), intent(in) :: cfg
    integer, intent(in) :: species_idx
    type(particle_species_spec), intent(inout) :: spec

    if (spec%has_target_macro_particles_per_batch .and. spec%target_macro_particles_per_batch /= -1_i32) then
      if (spec%target_macro_particles_per_batch <= 0_i32) then
        error stop species_config_path(species_idx)// &
          '.sampling.target_macro_particles_per_batch must be positive for weight division.'
      end if
    end if
    if (spec%has_target_macro_particles_per_batch .and. spec%target_macro_particles_per_batch == -1_i32) then
      if (species_idx == 1) error stop 'particles.species[1].sampling.target_macro_particles_per_batch cannot be -1.'
      if (.not. cfg%particle_species(1)%enabled .or. .not. cfg%particle_species(1)%has_w_particle .or. &
          .not. ieee_is_finite(cfg%particle_species(1)%w_particle) .or. cfg%particle_species(1)%w_particle <= 0.0_dp) then
        error stop species_config_path(species_idx)// &
          '.sampling.target_macro_particles_per_batch=-1 requires a positive particles.species[1].sampling.weight.'
      end if
    end if

    if (.not. ieee_is_finite(spec%number_density_m3) .or. spec%number_density_m3 <= 0.0_dp) then
      error stop species_config_path(species_idx)// &
        '.distribution must resolve to a finite number density > 0.'
    end if
  end subroutine validate_flux_driven_parameters

  subroutine resolve_flux_driven_weight(cfg, spec, physical_rate, species_idx)
    type(app_config), intent(in) :: cfg
    type(particle_species_spec), intent(inout) :: spec
    real(dp), intent(in) :: physical_rate
    integer, intent(in) :: species_idx

    if (.not. spec%has_target_macro_particles_per_batch) return
    if (spec%target_macro_particles_per_batch == -1_i32) then
      spec%w_particle = cfg%particle_species(1)%w_particle
    else
      spec%w_particle = physical_rate*cfg%sim%batch_duration/real(spec%target_macro_particles_per_batch, dp)
    end if
    if (.not. ieee_is_finite(spec%w_particle) .or. spec%w_particle <= 0.0_dp) then
      call stop_config_error(species_config_path(species_idx)// &
                             '.sampling.target_macro_particles_per_batch produced invalid '// &
                             species_config_path(species_idx)//'.sampling.weight.')
    end if
    spec%has_w_particle = .true.
  end subroutine resolve_flux_driven_weight

end submodule bem_app_config_parser_validate
