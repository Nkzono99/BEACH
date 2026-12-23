!> 外部モデルから species 別の固定表面電流を解決する。
module bem_surface_current_model
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: error_unit
  use bem_kinds, only: dp, i32
  use bem_constants, only: k_boltzmann, pi, qe
  use bem_app_config_types, only: app_config
  use bem_irradiation_cell_contract, only: &
    irradiation_cell_contract_type, resolve_irradiation_cell_contract, irradiation_cell_ok
  use bem_surface_closure_contract, only: surface_closure_contract_type
  use sheath_model, only: plasma_input, sheath_solver, sheath_matching_conditions, sheath_matching_iteration, &
                          emission_source, maxwellian_emission, observed_outflow_source, emitted_fluxes, SHEATH_OK, &
                          SHEATH_NUMERICAL_FAILURE, &
                          fixed_reservoir_input, fixed_reservoir_solver, fixed_reservoir_matching_conditions, &
                          fixed_reservoir_matching_iteration, maxwellian_electrons, kappa_electrons, &
                          rarefaction_secondaries, field_line_input, field_line_boundary_conditions, &
                          evaluate_field_line_boundary
  use bem_outflow_spectrum, only: outflow_spectrum_bins, outflow_spectrum_edges_ev
  use bem_string_utils, only: lower_ascii
  implicit none
  private

  type, extends(surface_closure_contract_type), public :: surface_current_model_result_type
    character(len=32) :: model = 'none'
    !> 外部根の枝。Zhao モデルは A / B / C、固定入射モデルと横流れモデルは閉じ方の枝（finite_column と crossflow は
    !! A / B / C、crossflow_linear は A / C、presheath は A / B_out / B_nw / C）。
    character(len=5) :: outer_branch = ''
    integer(i32) :: electron_species_idx = 0_i32
    integer(i32) :: photoelectron_species_idx = 0_i32
    logical :: photoelectron_active = .false.
    integer(i32) :: secondary_electron_species_idx = 0_i32
    real(dp) :: reference_area_m2 = 0.0_dp
    real(dp) :: phi0_v = 0.0_dp
    real(dp) :: phi_m_v = 0.0_dp
    !> 上流に接する E^2<0 の電位幅 [V] と、その内側の場の不足 sqrt(-min E^2) [V/m]。
    !! 電子drift時に許容幅または場の下限で受理したA/C根だけが非ゼロ。
    real(dp) :: upstream_negative_band_v = 0.0_dp
    real(dp) :: upstream_field_deficit_v_m = 0.0_dp
    real(dp) :: ambient_electron_density_m3 = 0.0_dp
    real(dp) :: electron_current_density_a_m2 = 0.0_dp
    real(dp) :: ion_current_density_a_m2 = 0.0_dp
    real(dp) :: photoelectron_emission_current_density_a_m2 = 0.0_dp
    real(dp) :: photoelectron_escape_current_density_a_m2 = 0.0_dp
    real(dp) :: photoelectron_return_current_density_a_m2 = 0.0_dp
    real(dp) :: net_current_density_a_m2 = 0.0_dp
    !> 固定入射モデルの B_out・B_nw で、外部モデルが置き換えて面へ戻す電子の数流束 [1/(m2 s)]。それ以外は 0。
    real(dp) :: outer_replaced_return_flux_m2_s = 0.0_dp
    !> 外部シースが壁放出として見るPE束 [1/(m2 s)] と平均法線エネルギー [eV]。
    real(dp) :: outer_photoelectron_flux_m2_s = 0.0_dp
    real(dp) :: outer_photoelectron_mean_energy_ev = 0.0_dp
    !> 外部源に使ったH外向きスペクトル [1/(m2 s)]、bin別。全て0は初期根の外部源（Zhao モデルは表面放出の半Maxwell源、
    !! 固定入射モデルと横流れモデルは表面から解いた解で面を上向きに横切る電子）。
    real(dp) :: outer_photoelectron_spectrum_m2_s(outflow_spectrum_bins) = 0.0_dp
    character(len=32) :: kinetic_contract = 'none'
  end type surface_current_model_result_type

  !> 外部モデルによらない面上の条件。Zhao モデルと固定入射モデルの条件型から作り、closure の写像はこれだけを読む。
  !! removed は面を外へ出て戻らない放出電子（脱出と、固定入射モデルで置き換えられる分）、return は同じ法線エネルギーで
  !! 戻る放出電子。electron_reflection は外部障壁の電位、replaced_* は置き換えて戻す電子の遠方エネルギー表。
  !! exterior_inflow_* は横流れモデルで面へ入る上流電子の表（端の分布）で、ほかのモデルでは大きさ 0。
  type :: outer_plane_type
    character(len=32) :: kinetic_contract = ''
    real(dp) :: ion_plane_speed_m_s = 0.0_dp
    logical :: has_ion_tangential_velocity = .false.
    real(dp) :: ion_tangential_velocity_m_s(3) = 0.0_dp
    logical :: has_surface_emission_flux = .false.
    real(dp) :: surface_emission_flux_m2_s = 0.0_dp
    character(len=5) :: branch = ''
    logical :: has_valley = .false.
    real(dp) :: plane_potential_v = 0.0_dp
    real(dp) :: plane_field_v_m = 0.0_dp
    real(dp) :: electron_path_minimum_v = 0.0_dp
    real(dp) :: ion_path_maximum_v = 0.0_dp
    real(dp) :: electron_reflection_potential_v = 0.0_dp
    real(dp) :: electron_reservoir_density_m3 = 0.0_dp
    real(dp) :: ion_reservoir_density_m3 = 0.0_dp
    real(dp) :: electron_inward_flux_m2_s = 0.0_dp
    real(dp) :: ion_inward_flux_m2_s = 0.0_dp
    real(dp) :: emitted_removed_flux_m2_s = 0.0_dp
    real(dp) :: emitted_return_flux_m2_s = 0.0_dp
    real(dp) :: upstream_negative_band_v = 0.0_dp
    real(dp) :: upstream_field_deficit_v_m = 0.0_dp
    real(dp), allocatable :: replaced_return_energy_edges_ev(:)
    real(dp), allocatable :: replaced_return_flux_m2_s(:)
    real(dp), allocatable :: exterior_inflow_energy_edges_ev(:)
    real(dp), allocatable :: exterior_inflow_flux_m2_s(:)
    logical :: exterior_inflow_use_target_count = .false.
  end type outer_plane_type

  public :: evaluate_surface_current_model
  public :: evaluate_surface_closure
  public :: solve_zhao_outflow_closure, refresh_zhao_outflow_closure
  public :: resolved_fixed_closure
  public :: solve_fixed_outflow_closure, refresh_fixed_outflow_closure, fixed_reservoir_closure

contains

  !> モデル固有の診断値をシミュレータへ漏らさず、境界契約だけを返す。
  subroutine evaluate_surface_closure(app, contract, cell)
    type(app_config), intent(in) :: app
    type(surface_closure_contract_type), intent(out) :: contract
    type(irradiation_cell_contract_type), intent(in), optional :: cell
    type(surface_current_model_result_type) :: detailed_result

    call evaluate_surface_current_model(app, detailed_result, cell)
    contract = detailed_result%surface_closure_contract_type
  end subroutine evaluate_surface_closure

  !> 設定されたmodelをdispatchし、固定電流closure用のtarget配列を返す。
  !! zhao_stationary で outer、fixed_reservoir で fixed_outer を渡すと、後の更新に使う外部解を返す。
  !! fixed_reservoir では表面から matching plane（z-high）までの高さ plane_height_m [m] が要る
  !! （irradiation_cell_contract_type%wall_height_above_mesh）。previous は solve_fixed_outflow_closure と同じ、先に追う
  !! 近い外部解で、fixed_outer と同じ変数は渡せない。
  subroutine evaluate_surface_current_model(app, result, cell, outer, fixed_outer, plane_height_m, previous)
    type(app_config), intent(in) :: app
    type(surface_current_model_result_type), intent(out) :: result
    type(irradiation_cell_contract_type), intent(in), optional :: cell
    type(sheath_matching_iteration), intent(out), optional :: outer
    type(fixed_reservoir_matching_iteration), intent(out), optional :: fixed_outer
    real(dp), intent(in), optional :: plane_height_m
    type(fixed_reservoir_matching_iteration), intent(in), optional :: previous
    type(sheath_matching_iteration) :: local_outer
    type(fixed_reservoir_matching_iteration) :: local_fixed
    type(irradiation_cell_contract_type) :: active_cell
    integer(i32) :: status
    character(len=256) :: message

    if (present(cell)) then
      active_cell = cell
    else
      call resolve_irradiation_cell_contract(app, active_cell, status, message)
      if (status /= irradiation_cell_ok) error stop trim(message)
    end if
    call allocate_closure_channels(app, result)
    result%model = trim(lower_ascii(app%surface_current%model))

    select case (trim(result%model))
    case ('none')
      return
    case ('zhao_stationary')
      call evaluate_zhao_stationary_current(app, result, active_cell, local_outer)
      if (present(outer)) outer = local_outer
    case ('fixed_reservoir')
      if (.not. present(plane_height_m)) error stop 'fixed_reservoir closure requires the matching-plane height.'
      call evaluate_fixed_reservoir_current(app, result, active_cell, plane_height_m, local_fixed, previous)
      if (present(fixed_outer)) fixed_outer = local_fixed
    case default
      error stop 'Unknown surface current model dispatch.'
    end select
  end subroutine evaluate_surface_current_model

  !> species別channelを未使用状態（既定値）で確保する。
  subroutine allocate_closure_channels(app, result)
    type(app_config), intent(in) :: app
    type(surface_current_model_result_type), intent(inout) :: result

    allocate (result%species(app%n_particle_species))
  end subroutine allocate_closure_channels

  !> 設定の表面放出を外部源として零電流根を解く。PEなしではType Cだけが成立する。
  subroutine evaluate_zhao_stationary_current(app, result, cell, outer)
    type(app_config), intent(in) :: app
    type(surface_current_model_result_type), intent(inout) :: result
    type(irradiation_cell_contract_type), intent(in) :: cell
    type(sheath_matching_iteration), intent(out) :: outer
    character(len=3) :: order
    character(len=256) :: message
    real(dp) :: source_density_m3, source_temperature_ev
    integer(i32) :: status
    logical :: success

    if (resolved_fixed_closure(app, cell) == 'field_line') then
      call evaluate_field_line_boundary_closure(app, cell, result, success, message)
      if (.not. success) then
        write (error_unit, '(a)') trim(message)
        error stop 'field_line surface-current root solve failed.'
      end if
      return
    end if
    call surface_photoelectron_source(app, source_density_m3, source_temperature_ev)
    order = elevation_order(app%surface_current%solar_elevation_deg)
    if (app%surface_current%photoelectron_source_scale <= 0.0_dp) then
      ! 外部根の更新ではSEE流出で他のbranchへ移れるよう、autoのままCを先に試す。
      select case (trim(lower_ascii(app%surface_current%zhao_branch)))
      case ('auto', 'c')
        order = 'CAB'
      case default
        error stop 'sheath.photoelectrons.source_scale=0 requires sheath.zhao.branch="auto" or "c".'
      end select
    end if
    call start_outer(app, cell, maxwellian_emission(source_density_m3, source_temperature_ev), order, outer, status, message)
    if (status /= SHEATH_OK) error stop 'Zhao stationary surface-current root solve failed: '//trim(message)
    call finish_outer_closure(app, zhao_plane(outer%conditions()), result, success, message, cell)
    if (.not. success) error stop 'Zhao stationary '//trim(message)
    call record_outer_source(app, result, source_density_m3, source_temperature_ev)
  end subroutine evaluate_zhao_stationary_current

  !> 設定の表面放出（PE の半 Maxwell 源）で表面から零電流解を解き、表面から plane_height_m [m] の matching plane で
  !! 評価した状態から固定入射モデル・横流れモデルの外部解を始める（sheath-model の initialize_from_wall）。外部源は
  !! 面を上向きに横切る電子で、受領値にはその束と平均法線エネルギーを記録する。
  subroutine evaluate_fixed_reservoir_current(app, result, cell, plane_height_m, outer, previous)
    type(app_config), intent(in) :: app
    type(surface_current_model_result_type), intent(inout) :: result
    type(irradiation_cell_contract_type), intent(in) :: cell
    real(dp), intent(in) :: plane_height_m
    type(fixed_reservoir_matching_iteration), intent(out) :: outer
    type(fixed_reservoir_matching_iteration), intent(in), optional :: previous
    character(len=512) :: message
    character(len=5) :: branch
    type(fixed_reservoir_input) :: reservoir
    type(fixed_reservoir_matching_conditions) :: plane
    real(dp) :: source_density_m3, source_temperature_ev
    integer(i32) :: status
    logical :: success

    if (resolved_fixed_closure(app, cell) == 'field_line') then
      call evaluate_field_line_boundary_closure(app, cell, result, success, message)
      if (.not. success) then
        write (error_unit, '(a)') trim(message)
        error stop 'field_line surface-current root solve failed.'
      end if
      return
    end if
    call surface_photoelectron_source(app, source_density_m3, source_temperature_ev)
    reservoir = fixed_outer_reservoir(app, cell, maxwellian_emission(source_density_m3, source_temperature_ev), &
                                      include_surface_secondaries=.true.)
    branch = fixed_branch_name(app%surface_current%fixed_reservoir_branch)
    if (resolved_fixed_closure(app, cell) == 'rarefaction') then
      if (branch == 'auto') branch = 'C A'
      if (source_density_m3 <= 0.0_dp .and. reservoir%secondaries%peak_yield <= 0.0_dp) then
        ! No wall photoelectrons or surface secondaries. Reflected wind enters only via observed crossings.
        call outer%initialize(reservoir, fixed_solver(app, cell), status, message, branch='C')
      else
        call outer%initialize_from_wall(reservoir, fixed_solver(app, cell), plane_height_m, status, message, initial_order=branch)
        if (status == SHEATH_NUMERICAL_FAILURE) then
          ! A finite C root at grazing incidence can miss the wall-profile interpolation by a few mV.
          write (error_unit, '(a)') 'WARNING: rarefaction, retrying with a 0.01 V profile tolerance. '//trim(message)
          call outer%initialize_from_wall(reservoir, fixed_solver(app, cell), plane_height_m, status, message, &
                                          initial_order=branch, potential_tolerance_v=0.01_dp)
        end if
      end if
    else if (branch == 'auto') then
      call outer%initialize_from_wall(reservoir, fixed_solver(app, cell), plane_height_m, status, message, start=previous)
    else
      call outer%initialize_from_wall(reservoir, fixed_solver(app, cell), plane_height_m, status, message, initial_order=branch)
      ! initialize_from_wall は枝の方針を auto にするので、面の外部源で設定の枝だけを解き直し、更新でもその枝に限る。
      if (status == SHEATH_OK) then
        reservoir%emission = outer%source()
        reservoir%secondaries%peak_yield = 0.0_dp
        call outer%initialize(reservoir, fixed_solver(app, cell), status, message, branch=branch)
      end if
    end if
    if (status /= SHEATH_OK) then
      write (error_unit, '(a)') trim(message)
      error stop 'fixed_reservoir surface-current root solve failed.'
    end if
    plane = outer%conditions()
    call fixed_reservoir_closure(app, plane, cell, result, success, message)
    if (.not. success) then
      write (error_unit, '(a)') trim(message)
      error stop 'fixed_reservoir surface current assignment failed.'
    end if
    reservoir%emission = outer%source()
    result%outer_photoelectron_flux_m2_s = plane%emitted_outward_flux_m2_s
    result%outer_photoelectron_mean_energy_ev = reservoir%emission%mean_normal_energy()
  end subroutine evaluate_fixed_reservoir_current

  !> 表面放出はそのままに、matching planeで観測したPE流出を外部Zhaoシースの放出源として零電流根を解き直す。
  !!
  !! 周期セルは外部シースから見て一様な壁なので、外部の1-D解は壁から出るPEとしてH通過流出だけを見る。
  !! 合算した流出スペクトルを使い、省略時だけ half-Maxwellian とする。前回の外部状態は持たず、
  !! preferred_branch を先に試す。outer を渡すと、後の更新に使う外部解を返す。
  subroutine solve_zhao_outflow_closure( &
    app, outer_flux_m2_s, outer_mean_energy_ev, preferred_branch, result, success, message, &
    outer_spectrum_m2_s, cell, outer &
    )
    type(app_config), intent(in) :: app
    real(dp), intent(in) :: outer_flux_m2_s, outer_mean_energy_ev
    character(len=1), intent(in) :: preferred_branch
    type(surface_current_model_result_type), intent(out) :: result
    logical, intent(out) :: success
    character(len=*), intent(out) :: message
    !> H外向きスペクトル [1/(m2 s)]、bin別。省略時は束と平均法線エネルギーの半Maxwell源とする。
    real(dp), intent(in), optional :: outer_spectrum_m2_s(outflow_spectrum_bins)
    type(irradiation_cell_contract_type), intent(in), optional :: cell
    type(sheath_matching_iteration), intent(out), optional :: outer
    type(sheath_matching_iteration) :: local_outer
    type(irradiation_cell_contract_type) :: active_cell
    type(emission_source) :: source
    integer(i32) :: status
    character(len=256) :: root_message

    success = .false.
    message = ''
    if (present(cell)) then
      active_cell = cell
    else
      call resolve_irradiation_cell_contract(app, active_cell, status, message)
      if (status /= irradiation_cell_ok) return
    end if
    call outer_emission(app, outer_flux_m2_s, outer_mean_energy_ev, source, success, message, outer_spectrum_m2_s)
    if (.not. success) return
    ! 外部根の解き直しでは表面の太陽高度ではなく、前回のbranchを優先して連続性を保つ。
    call start_outer(app, active_cell, source, preferred_order(preferred_branch), local_outer, status, root_message)
    success = status == SHEATH_OK
    if (.not. success) then
      message = 'outer Zhao zero-current root was not found for the observed photoelectron outflow: '// &
                trim(root_message)
      return
    end if
    call finish_observed_closure( &
      app, zhao_plane(local_outer%conditions()), outer_flux_m2_s, outer_mean_energy_ev, result, success, message, &
      outer_spectrum_m2_s, active_cell &
      )
    if (present(outer)) outer = local_outer
  end subroutine solve_zhao_outflow_closure

  !> 外部解を観測したH外向き流出で更新する。前回の根を初期値にし、同じbranchを先に試す。
  !! 根が解けないか、解けた根の closure を棄却したときは outer を前回のまま残し、success=.false. を返す。
  !! 呼出し側はこのとき前回の closure を使い続けるので、外部根もそれと揃えておく。
  subroutine refresh_zhao_outflow_closure( &
    app, outer, outer_flux_m2_s, outer_mean_energy_ev, outer_spectrum_m2_s, cell, result, success, message &
    )
    type(app_config), intent(in) :: app
    type(sheath_matching_iteration), intent(inout) :: outer
    real(dp), intent(in) :: outer_flux_m2_s, outer_mean_energy_ev
    real(dp), intent(in) :: outer_spectrum_m2_s(outflow_spectrum_bins)
    type(irradiation_cell_contract_type), intent(in) :: cell
    type(surface_current_model_result_type), intent(out) :: result
    logical, intent(out) :: success
    character(len=*), intent(out) :: message
    type(sheath_matching_iteration) :: candidate
    type(emission_source) :: source
    integer(i32) :: status
    character(len=256) :: root_message

    call outer_emission(app, outer_flux_m2_s, outer_mean_energy_ev, source, success, message, outer_spectrum_m2_s)
    if (.not. success) return
    candidate = outer
    call candidate%update(source, status, root_message)
    success = status == SHEATH_OK
    if (.not. success) then
      message = 'outer Zhao zero-current root was not found for the observed photoelectron outflow: '// &
                trim(root_message)
      return
    end if
    call finish_observed_closure( &
      app, zhao_plane(candidate%conditions()), outer_flux_m2_s, outer_mean_energy_ev, result, success, message, &
      outer_spectrum_m2_s, cell &
      )
    if (success) outer = candidate
  end subroutine refresh_zhao_outflow_closure

  !> 固定入射モデルの面上条件から species 別の固定電流 target と境界写像を作る。外部源の受領値は記録しない。
  subroutine fixed_reservoir_closure(app, conditions, cell, result, success, message)
    type(app_config), intent(in) :: app
    type(fixed_reservoir_matching_conditions), intent(in) :: conditions
    type(irradiation_cell_contract_type), intent(in) :: cell
    type(surface_current_model_result_type), intent(out) :: result
    logical, intent(out) :: success
    character(len=*), intent(out) :: message

    call allocate_closure_channels(app, result)
    result%model = 'fixed_reservoir'
    call finish_outer_closure(app, fixed_plane(app, conditions), result, success, message, cell)
  end subroutine fixed_reservoir_closure

  !> 観測した H 外向き流出スペクトルを固定入射モデルの放出源として零電流根を解く（外部根を更新した後の checkpoint
  !! からの再構成）。branch を先に試し、設定の枝が auto なら残りの枝も試す。outer に後の更新に使う外部解を返す。
  !! previous に近い上流条件の外部解（少しずつ動く太陽の 1 つ前の batch など）を渡すと、横流れモデルはその根から
  !! 始め、届かないときだけ最初から探す。収束と物理の検査はどちらも同じ。outer と同じ変数は渡せない。
  subroutine solve_fixed_outflow_closure( &
    app, outer_flux_m2_s, outer_mean_energy_ev, branch, result, success, message, outer_spectrum_m2_s, cell, outer, &
    previous &
    )
    type(app_config), intent(in) :: app
    real(dp), intent(in) :: outer_flux_m2_s, outer_mean_energy_ev
    character(len=*), intent(in) :: branch
    type(surface_current_model_result_type), intent(out) :: result
    logical, intent(out) :: success
    character(len=*), intent(out) :: message
    !> H外向きスペクトル [1/(m2 s)]、bin別。
    real(dp), intent(in) :: outer_spectrum_m2_s(outflow_spectrum_bins)
    type(irradiation_cell_contract_type), intent(in) :: cell
    type(fixed_reservoir_matching_iteration), intent(out) :: outer
    type(fixed_reservoir_matching_iteration), intent(in), optional :: previous
    type(emission_source) :: source
    integer(i32) :: status
    character(len=512) :: root_message

    if (trim(app%surface_current%fixed_reservoir_closure) == 'field_line') then
      call solve_field_line_outflow_closure(app, outer_flux_m2_s, outer_mean_energy_ev, outer_spectrum_m2_s, cell, &
                                            result, success, message)
      return
    end if
    call outer_emission(app, outer_flux_m2_s, outer_mean_energy_ev, source, success, message, outer_spectrum_m2_s)
    if (.not. success) return
    call start_fixed_outer(app, cell, source, branch, outer, status, root_message, previous)
    success = status == SHEATH_OK
    if (.not. success) then
      message = 'outer fixed-reservoir zero-current root was not found for the observed outflow: '//trim(root_message)
      return
    end if
    call finish_observed_closure( &
      app, fixed_plane(app, outer%conditions()), outer_flux_m2_s, outer_mean_energy_ev, result, success, message, &
      outer_spectrum_m2_s, cell &
      )
  end subroutine solve_fixed_outflow_closure

  !> 固定入射モデルの外部解を観測した H 外向き流出で更新する。現在の枝を先に試し、B_out は前回の谷から継続する。
  !! 根が解けないか closure を棄却したときは outer を前回のまま残し、success=.false. を返す。
  subroutine refresh_fixed_outflow_closure( &
    app, outer, outer_flux_m2_s, outer_mean_energy_ev, outer_spectrum_m2_s, cell, result, success, message &
    )
    type(app_config), intent(in) :: app
    type(fixed_reservoir_matching_iteration), intent(inout) :: outer
    real(dp), intent(in) :: outer_flux_m2_s, outer_mean_energy_ev
    real(dp), intent(in) :: outer_spectrum_m2_s(outflow_spectrum_bins)
    type(irradiation_cell_contract_type), intent(in) :: cell
    type(surface_current_model_result_type), intent(out) :: result
    logical, intent(out) :: success
    character(len=*), intent(out) :: message
    type(fixed_reservoir_matching_iteration) :: candidate
    type(emission_source) :: source
    integer(i32) :: status
    character(len=512) :: root_message

    if (trim(app%surface_current%fixed_reservoir_closure) == 'field_line') then
      call solve_field_line_outflow_closure(app, outer_flux_m2_s, outer_mean_energy_ev, outer_spectrum_m2_s, cell, &
                                            result, success, message)
      return
    end if
    call outer_emission(app, outer_flux_m2_s, outer_mean_energy_ev, source, success, message, outer_spectrum_m2_s)
    if (.not. success) return
    candidate = outer
    call candidate%update(source, status, root_message)
    success = status == SHEATH_OK
    if (.not. success) then
      message = 'outer fixed-reservoir zero-current root was not found for the observed outflow: '//trim(root_message)
      return
    end if
    call finish_observed_closure( &
      app, fixed_plane(app, candidate%conditions()), outer_flux_m2_s, outer_mean_energy_ev, result, success, message, &
      outer_spectrum_m2_s, cell &
      )
    if (success) outer = candidate
  end subroutine refresh_fixed_outflow_closure

  !> 観測した束・平均法線エネルギー・スペクトルから外部の放出源を作る。
  subroutine outer_emission(app, outer_flux_m2_s, outer_mean_energy_ev, source, success, message, outer_spectrum_m2_s)
    type(app_config), intent(in) :: app
    real(dp), intent(in) :: outer_flux_m2_s, outer_mean_energy_ev
    type(emission_source), intent(out) :: source
    logical, intent(out) :: success
    character(len=*), intent(out) :: message
    real(dp), intent(in), optional :: outer_spectrum_m2_s(outflow_spectrum_bins)
    integer(i32) :: status

    success = .false.
    message = ''
    if (.not. all(ieee_is_finite([outer_flux_m2_s, outer_mean_energy_ev])) .or. &
        outer_flux_m2_s <= 0.0_dp .or. outer_mean_energy_ev <= 0.0_dp) then
      message = 'outer photoelectron source must have positive finite flux and mean normal energy.'
      return
    end if
    if (present(outer_spectrum_m2_s)) then
      call observed_outflow_source(outflow_spectrum_edges_ev(), outer_spectrum_m2_s, source, status, message)
      if (status /= SHEATH_OK) then
        message = 'outer photoelectron spectrum must be finite, nonnegative, and nonzero.'
        return
      end if
    else
      source = maxwellian_emission(1.0_dp, outer_mean_energy_ev)
      source = source%with_outward_flux(outer_flux_m2_s, surface_electron_mass(app))
    end if
    success = .true.
  end subroutine outer_emission

  !> 観測した外部源で解いた外部解から closure を作り、外部源の受領値を記録する。
  subroutine finish_observed_closure( &
    app, plane, outer_flux_m2_s, outer_mean_energy_ev, result, success, message, outer_spectrum_m2_s, cell &
    )
    type(app_config), intent(in) :: app
    type(outer_plane_type), intent(in) :: plane
    real(dp), intent(in) :: outer_flux_m2_s, outer_mean_energy_ev
    type(surface_current_model_result_type), intent(out) :: result
    logical, intent(out) :: success
    character(len=*), intent(out) :: message
    real(dp), intent(in), optional :: outer_spectrum_m2_s(outflow_spectrum_bins)
    type(irradiation_cell_contract_type), intent(in) :: cell

    call allocate_closure_channels(app, result)
    result%model = trim(lower_ascii(app%surface_current%model))
    call finish_outer_closure(app, plane, result, success, message, cell)
    result%outer_photoelectron_flux_m2_s = outer_flux_m2_s
    result%outer_photoelectron_mean_energy_ev = outer_mean_energy_ev
    if (present(outer_spectrum_m2_s)) result%outer_photoelectron_spectrum_m2_s = outer_spectrum_m2_s
  end subroutine finish_observed_closure

  !> 設定の太陽高度・基準密度・倍率から、表面放出するhalf-MaxwellianのMaxwell規格化密度と温度を返す。
  subroutine surface_photoelectron_source(app, density_m3, temperature_ev)
    type(app_config), intent(in) :: app
    real(dp), intent(out) :: density_m3, temperature_ev
    integer(i32) :: electron_idx, photo_idx

    electron_idx = species_index(app, app%surface_current%electron_species)
    density_m3 = 0.0_dp
    ! PEなしでは源密度0のMaxwell源を渡す。温度は解に寄与しない。
    temperature_ev = app%particle_species(electron_idx)%temperature_k*k_boltzmann/qe
    if (app%surface_current%photoelectron_source_scale <= 0.0_dp) return
    photo_idx = species_index(app, app%surface_current%photoelectron_species)
    temperature_ev = app%particle_species(photo_idx)%temperature_k*k_boltzmann/qe
    density_m3 = app%surface_current%photoelectron_source_scale*app%surface_current%photoelectron_ref_density_m3* &
                 sin(app%surface_current%solar_elevation_deg*pi/180.0_dp)
  end subroutine surface_photoelectron_source

  !> 設定のbranchで外部根を解く。auto では order の順に試し、明示したbranchではそれだけを解く。
  subroutine start_outer(app, cell, emission, order, outer, status, message)
    type(app_config), intent(in) :: app
    type(irradiation_cell_contract_type), intent(in) :: cell
    type(emission_source), intent(in) :: emission
    character(len=3), intent(in) :: order
    type(sheath_matching_iteration), intent(out) :: outer
    integer(i32), intent(out) :: status
    character(len=*), intent(out) :: message
    character(len=:), allocatable :: branch

    branch = trim(lower_ascii(app%surface_current%zhao_branch))
    if (branch == 'auto') then
      call outer%initialize(zhao_outer_plasma(app, cell, emission), zhao_solver(app), status, message, &
                            initial_order=order)
    else
      call outer%initialize(zhao_outer_plasma(app, cell, emission), zhao_solver(app), status, message, branch=branch)
    end if
  end subroutine start_outer

  !> 太陽高度20度未満ではC、A、B、それ以外はA、B、Cの順に試す。
  pure character(len=3) function elevation_order(solar_elevation_deg) result(order)
    real(dp), intent(in) :: solar_elevation_deg

    order = 'ABC'
    if (solar_elevation_deg < 20.0_dp) order = 'CAB'
  end function elevation_order

  !> preferred_branch を先頭にし、残りをA、B、Cの順に並べる。不明なbranchではA、B、C。
  pure character(len=3) function preferred_order(preferred_branch) result(order)
    character(len=1), intent(in) :: preferred_branch
    character(len=3), parameter :: branches = 'ABC'
    character(len=1) :: preferred
    integer :: i

    preferred = preferred_branch
    if (preferred >= 'a' .and. preferred <= 'z') preferred = achar(iachar(preferred) - 32)
    order = branches
    if (preferred == ' ' .or. index(branches, preferred) == 0) return
    order = preferred
    do i = 1, 3
      if (branches(i:i) /= preferred) order = trim(order)//branches(i:i)
    end do
  end function preferred_order

  !> 外部シースの上流状態。ionは ion species の温度と設定の圧力係数を持つ上流接続の流体ビーム
  !! (Sana & Mishra 2026)、電子は設定の内向きdriftを持つ上流Maxwell分布とする。太陽風では T_i が
  !! 入口エネルギーよりはるかに小さく、根への影響は 0.1 mV 以下である。
  function zhao_outer_plasma(app, cell, emission) result(plasma)
    type(app_config), intent(in) :: app
    type(irradiation_cell_contract_type), intent(in) :: cell
    type(emission_source), intent(in) :: emission
    type(plasma_input) :: plasma
    integer(i32) :: electron_idx, ion_idx

    electron_idx = species_index(app, app%surface_current%electron_species)
    ion_idx = species_index(app, app%surface_current%ion_species)
    plasma%ion_density_m3 = app%particle_species(ion_idx)%number_density_m3
    plasma%electron_temperature_ev = app%particle_species(electron_idx)%temperature_k*k_boltzmann/qe
    plasma%ion_temperature_ev = app%particle_species(ion_idx)%temperature_k*k_boltzmann/qe
    plasma%ion_pressure_factor = app%surface_current%zhao_ion_pressure_factor
    plasma%electron_drift_mps = -cell%outward_normal_velocity(app%particle_species(electron_idx)%drift_velocity)
    plasma%ion_entry_speed_mps = -cell%outward_normal_velocity(app%particle_species(ion_idx)%drift_velocity)
    plasma%ion_mass_kg = app%particle_species(ion_idx)%m_particle
    plasma%electron_mass_kg = app%particle_species(electron_idx)%m_particle
    plasma%emission = emission
  end function zhao_outer_plasma

  !> 内向きdriftのある電子で反射集団を持つA/Cは無限遠へ接続できず、
  !! upstream_band_tolerance と upstream_field_floor_v_m が共に 0 なら sheath-model が棄却する。
  function zhao_solver(app) result(solver)
    type(app_config), intent(in) :: app
    type(sheath_solver) :: solver

    solver%search%upstream_band_tolerance = app%surface_current%zhao_upstream_band_tolerance
    solver%search%upstream_field_floor_v_m = app%surface_current%zhao_upstream_field_floor_v_m
  end function zhao_solver

  !> 設定の枝で固定入射モデルの外部根を解く。明示した枝ではそれだけを解く（更新でも同じ）。auto では first_branch が
  !! 閉じ方の枝に含まれれば先頭に置き、残りの枝を順に試す。横流れモデルと希薄波モデルは放出源ごとに根を 1 つ解き、その枝が
  !! 並べた枝にあれば受け取る。previous は横流れモデルが先に追う近い外部解。
  subroutine start_fixed_outer(app, cell, emission, first_branch, outer, status, message, previous)
    type(app_config), intent(in) :: app
    type(irradiation_cell_contract_type), intent(in) :: cell
    type(emission_source), intent(in) :: emission
    character(len=*), intent(in) :: first_branch
    type(fixed_reservoir_matching_iteration), intent(out) :: outer
    integer(i32), intent(out) :: status
    character(len=*), intent(out) :: message
    type(fixed_reservoir_matching_iteration), intent(in), optional :: previous
    character(len=5), parameter :: column_branches(3) = [character(len=5) :: 'A', 'B', 'C']
    character(len=5), parameter :: linear_branches(2) = [character(len=5) :: 'A', 'C']
    character(len=5), parameter :: presheath_branches(4) = [character(len=5) :: 'A', 'B_out', 'B_nw', 'C']
    character(len=5) :: branch
    character(len=32) :: order

    branch = fixed_branch_name(app%surface_current%fixed_reservoir_branch)
    if (branch /= 'auto') then
      call outer%initialize(fixed_outer_reservoir(app, cell, emission), fixed_solver(app, cell), status, message, &
                            branch=branch, start=previous)
    else
      select case (resolved_fixed_closure(app, cell))
      case ('rarefaction', 'crossflow_linear')
        order = ordered_branches(first_branch, linear_branches)
      case ('finite_column', 'crossflow')
        order = ordered_branches(first_branch, column_branches)
      case default
        order = ordered_branches(first_branch, presheath_branches)
      end select
      call outer%initialize(fixed_outer_reservoir(app, cell, emission), fixed_solver(app, cell), status, message, &
                            initial_order=order, start=previous)
    end if
  end subroutine start_fixed_outer

  pure character(len=32) function ordered_branches(first_branch, branches) result(order)
    character(len=*), intent(in) :: first_branch
    character(len=5), intent(in) :: branches(:)
    integer :: i

    order = ''
    if (len_trim(first_branch) > 0 .and. any(branches == first_branch)) order = trim(first_branch)
    do i = 1, size(branches)
      if (len_trim(first_branch) > 0 .and. branches(i) == first_branch) cycle
      if (len_trim(order) == 0) then
        order = trim(branches(i))
      else
        order = trim(order)//' '//trim(branches(i))
      end if
    end do
  end function ordered_branches

  !> 設定の枝名（小文字）を sheath-model の枝名へ写す。auto はそのまま。
  pure character(len=5) function fixed_branch_name(config_branch) result(branch)
    character(len=*), intent(in) :: config_branch

    select case (trim(config_branch))
    case ('a')
      branch = 'A'
    case ('b')
      branch = 'B'
    case ('c')
      branch = 'C'
    case ('b_out')
      branch = 'B_out'
    case ('b_nw')
      branch = 'B_nw'
    case default
      branch = 'auto'
    end select
  end function fixed_branch_name

  !> 固定入射モデルの遠方リザーバー。電子は設定の電子種の密度・温度・内向き drift の Maxwell 分布または
  !! 3 次元 kappa 分布（コア温度 T_kin*(1 - 3/(2 kappa))）1 成分で、密度を外部根で調整しない。
  !! include_surface_secondaries=.true. のとき（壁からの初期根 initialize_from_wall）のみ、電子種が
  !! Whipple SEE で二次電子種を放出する設定なら表面 SEE パラメータを渡す。観測流出スペクトルからの更新時は
  !! ボックス内で生成された物理 SEE が流出ビンに含まれるため渡さない（二重計上しない）。
  function fixed_outer_reservoir(app, cell, emission, include_surface_secondaries) result(reservoir)
    type(app_config), intent(in) :: app
    type(irradiation_cell_contract_type), intent(in) :: cell
    type(emission_source), intent(in) :: emission
    logical, intent(in), optional :: include_surface_secondaries
    type(fixed_reservoir_input) :: reservoir
    integer(i32) :: electron_idx, ion_idx, secondary_idx
    real(dp) :: electron_temp_ev, electron_drift_mps, secondary_temp_ev
    logical :: pass_secondaries

    electron_idx = species_index(app, app%surface_current%electron_species)
    ion_idx = species_index(app, app%surface_current%ion_species)
    pass_secondaries = .false.
    if (present(include_surface_secondaries)) pass_secondaries = include_surface_secondaries
    associate (electron => app%particle_species(electron_idx), ion => app%particle_species(ion_idx))
      electron_temp_ev = electron%temperature_k*k_boltzmann/qe
      electron_drift_mps = -cell%outward_normal_velocity(electron%drift_velocity)
      if (resolved_fixed_closure(app, cell) == 'rarefaction') electron_drift_mps = 0.0_dp
      if (electron%has_kappa) then
        reservoir%electrons = [kappa_electrons(electron%number_density_m3, &
                                               electron_temp_ev*(1.0_dp - 1.5_dp/electron%kappa), &
                                               electron%kappa, electron_drift_mps)]
      else
        reservoir%electrons = [maxwellian_electrons(electron%number_density_m3, electron_temp_ev, electron_drift_mps)]
      end if
      reservoir%electron_mass_kg = electron%m_particle
      reservoir%ion_density_m3 = ion%number_density_m3
      reservoir%ion_entry_speed_mps = -cell%outward_normal_velocity(ion%drift_velocity)
      reservoir%ion_temperature_ev = ion%temperature_k*k_boltzmann/qe
      reservoir%ion_mass_kg = ion%m_particle
      if (pass_secondaries .and. len_trim(app%surface_current%secondary_electron_species) > 0 .and. &
          (resolved_fixed_closure(app, cell) == 'rarefaction' .or. &
           resolved_fixed_closure(app, cell) == 'crossflow' .or. &
           resolved_fixed_closure(app, cell) == 'crossflow_linear')) then
        secondary_idx = species_index(app, app%surface_current%secondary_electron_species)
        if (electron%secondary_emission_enabled .and. &
            electron%secondary_emission_target_idx == secondary_idx .and. &
            trim(lower_ascii(electron%secondary_emission_model)) == 'whipple') then
          secondary_temp_ev = app%particle_species(secondary_idx)%temperature_k*k_boltzmann/qe
          if (secondary_temp_ev > 0.0_dp .and. electron%secondary_emission_yield_max > 0.0_dp .and. &
              electron%secondary_emission_energy_max_ev > 0.0_dp) then
            reservoir%secondaries = rarefaction_secondaries( &
                                    peak_yield=electron%secondary_emission_yield_max, &
                                    peak_energy_ev=electron%secondary_emission_energy_max_ev, &
                                    temperature_ev=secondary_temp_ev &
                                    )
          end if
        end if
      end if
    end associate
    reservoir%emission = emission
  end function fixed_outer_reservoir

  !> 設定の閉じ方と有限箱の高さを持つ固定入射モデルのソルバー。数値設定は sheath-model の既定値
  !! （横流れモデルの閉じ方には数値設定も幾何の入力もない）。
  function fixed_solver(app, cell) result(solver)
    type(app_config), intent(in) :: app
    type(irradiation_cell_contract_type), intent(in) :: cell
    type(fixed_reservoir_solver) :: solver

    solver%closure = resolved_fixed_closure(app, cell)
    solver%height_m = app%surface_current%fixed_reservoir_height_m
  end function fixed_solver

  !> Choose the actual inlet from the signed normal wind and illumination, never from PIC shot noise.
  function resolved_fixed_closure(app, cell) result(name)
    type(app_config), intent(in) :: app
    type(irradiation_cell_contract_type), intent(in) :: cell
    character(len=32) :: name
    integer(i32) :: e, i
    real(dp) :: speed, sound_speed

    name = app%surface_current%fixed_reservoir_closure
    if (name /= 'diurnal') return
    name = 'rarefaction'
    if (app%surface_current%photoelectron_source_scale <= 0.0_dp .or. app%surface_current%solar_elevation_deg <= 0.0_dp) return
    e = species_index(app, app%surface_current%electron_species)
    i = species_index(app, app%surface_current%ion_species)
    speed = -cell%outward_normal_velocity(app%particle_species(i)%drift_velocity)
    sound_speed = sqrt(k_boltzmann*(app%particle_species(e)%temperature_k + app%particle_species(i)%temperature_k)/ &
                       app%particle_species(i)%m_particle)
    if (speed >= sound_speed) name = 'crossflow'
  end function resolved_fixed_closure

  !> Zhao モデルの面上の条件。外部障壁は経路の極値電位で、同じ法線エネルギーで戻らない放出電子は脱出だけである。
  function zhao_plane(conditions) result(plane)
    type(sheath_matching_conditions), intent(in) :: conditions
    type(outer_plane_type) :: plane

    plane%kinetic_contract = 'zhao_barrier_v1'
    plane%branch = conditions%branch
    plane%has_valley = conditions%branch == 'A'
    plane%plane_potential_v = conditions%plane_potential_v
    plane%plane_field_v_m = conditions%plane_field_v_m
    plane%electron_path_minimum_v = conditions%electron_path_minimum_v
    plane%ion_path_maximum_v = conditions%ion_path_maximum_v
    plane%electron_reflection_potential_v = conditions%electron_path_minimum_v
    plane%electron_reservoir_density_m3 = conditions%electron_reservoir_density_m3
    plane%ion_reservoir_density_m3 = conditions%ion_reservoir_density_m3
    plane%electron_inward_flux_m2_s = conditions%electron_inward_flux_m2_s
    plane%ion_inward_flux_m2_s = conditions%ion_inward_flux_m2_s
    plane%emitted_removed_flux_m2_s = conditions%emitted_escape_flux_m2_s
    plane%emitted_return_flux_m2_s = conditions%emitted_return_flux_m2_s
    plane%upstream_negative_band_v = conditions%upstream_negative_band_v
    plane%upstream_field_deficit_v_m = conditions%upstream_field_deficit_v_m
    allocate (plane%replaced_return_energy_edges_ev(0), plane%replaced_return_flux_m2_s(0))
    allocate (plane%exterior_inflow_energy_edges_ev(0), plane%exterior_inflow_flux_m2_s(0))
  end function zhao_plane

  !> 固定入射モデルの面上の条件。流入電子は遠方の電子成分そのもの（密度を調整しない）。B_out・B_nw では
  !! 外向き電子のうち帯より上で折り返す分を外部モデルが吸収し、replaced_return の表で置き換えて戻す。
  !! closure から見ると、その分は脱出と同じく面を出て戻らない電子で、置き換えた電子は面へ入る電子に加わる。
  !! 横流れモデル（crossflow、crossflow_linear）では、流入電子は遠方の成分ではなく端の分布の表（exterior_inward）で、
  !! 置き換えはない。経路の最低電位は面と内層の端の間の値（A の谷、B の端、C の面）で、0 V より高いこともある。
  function fixed_plane(app, conditions) result(plane)
    type(app_config), intent(in) :: app
    type(fixed_reservoir_matching_conditions), intent(in) :: conditions
    type(outer_plane_type) :: plane
    logical :: crossflow

    ! conditions%closure は sheath-model の名前で返る。
    crossflow = conditions%closure == 'crossflow' .or. conditions%closure == 'crossflow_linear'
    plane%kinetic_contract = 'fixed_reservoir_barrier_v1'
    if (crossflow) plane%kinetic_contract = 'crossflow_edge_table_v1'
    if (conditions%closure == 'rarefaction') then
      plane%kinetic_contract = 'rarefaction_sonic_v1'
      plane%ion_plane_speed_m_s = sqrt(conditions%ion_entry_speed_mps**2 + 2.0_dp*qe* &
                                       (conditions%ion_entry_potential_v - conditions%plane_potential_v)/ &
                                       app%particle_species(species_index(app, app%surface_current%ion_species))%m_particle)
    end if
    plane%branch = conditions%branch
    plane%has_valley = trim(conditions%branch) == 'A' .or. trim(conditions%branch) == 'B_out'
    ! 横流れモデルの B は面が最高点で、電子が越える最低電位は内層の端にある。
    if (crossflow) plane%has_valley = trim(conditions%branch) /= 'C'
    plane%plane_potential_v = conditions%plane_potential_v
    plane%plane_field_v_m = conditions%plane_field_v_m
    plane%electron_path_minimum_v = conditions%electron_path_minimum_v
    plane%ion_path_maximum_v = conditions%ion_path_maximum_v
    plane%electron_reflection_potential_v = conditions%electron_reflection_potential_v
    plane%electron_reservoir_density_m3 = sum(conditions%electrons%density_m3)
    plane%ion_reservoir_density_m3 = conditions%ion_reservoir_density_m3
    plane%electron_inward_flux_m2_s = conditions%electron_inward_flux_m2_s
    plane%ion_inward_flux_m2_s = conditions%ion_inward_flux_m2_s
    plane%emitted_removed_flux_m2_s = conditions%emitted_outward_flux_m2_s - conditions%emitted_reflected_flux_m2_s
    plane%emitted_return_flux_m2_s = conditions%emitted_reflected_flux_m2_s
    plane%replaced_return_energy_edges_ev = conditions%replaced_return_energy_edges_ev
    plane%replaced_return_flux_m2_s = conditions%replaced_return_flux_m2_s
    if (crossflow) then
      plane%exterior_inflow_energy_edges_ev = conditions%exterior_inward_energy_edges_ev
      plane%exterior_inflow_flux_m2_s = conditions%exterior_inward_flux_m2_s
    else
      allocate (plane%exterior_inflow_energy_edges_ev(0), plane%exterior_inflow_flux_m2_s(0))
    end if
  end function fixed_plane

  !> 斜め IMF 磁力線移流モデルの接点座標 (X_perp, side) を解決する。
  !! field_line_x_r が未指定の固定太陽では、solar_elevation_deg と imf_cone_angle_deg と field_line_side から導出する。
  subroutine resolve_field_line_contact(app, x_r, side, success, message)
    type(app_config), intent(in) :: app
    real(dp), intent(out) :: x_r
    integer(i32), intent(out) :: side
    logical, intent(out) :: success
    character(len=*), intent(out) :: message
    real(dp) :: theta_rad, alpha_rad

    success = .false.
    message = ''
    side = app%surface_current%field_line_side
    if (side /= -1_i32 .and. side /= 1_i32) then
      message = 'field_line_side must be -1 or 1.'
      return
    end if
    if (app%surface_current%has_field_line_x_r) then
      x_r = app%surface_current%field_line_x_r
    else if (app%surface_current%photoelectron_source_scale <= 0.0_dp) then
      message = 'field_line closure with source_scale=0 requires field_line_x_r.'
      return
    else
      theta_rad = app%surface_current%imf_cone_angle_deg*pi/180.0_dp
      alpha_rad = app%surface_current%solar_elevation_deg*pi/180.0_dp
      if (side == -1_i32) then
        x_r = cos(theta_rad + alpha_rad)
      else
        x_r = -cos(theta_rad - alpha_rad)
      end if
    end if
    if (.not. ieee_is_finite(x_r) .or. abs(x_r) >= 1.0_dp) then
      message = 'Resolved field_line_x_r must be finite and strictly within (-1, 1).'
      return
    end if
    success = .true.
  end subroutine resolve_field_line_contact

  !> 斜め IMF 磁力線移流モデル（sheath-model の evaluate_field_line_boundary）から closure と境界写像を作る。
  !! field_line_gyro_escape が真かつ磁気傾角 psi > 0 のときは、maxwellian_gyro_escape で得た脱出率比で光電子源を
  !! 減衰して自己無撞着に再解法し、ジャイロ帰還分を表面帰還 target へ組み込む（正味電流は 0 のまま）。
  subroutine evaluate_field_line_boundary_closure(app, cell, result, success, message, emission_scale, &
                                                  photo_temperature_override_ev)
    type(app_config), intent(in) :: app
    type(irradiation_cell_contract_type), intent(in) :: cell
    type(surface_current_model_result_type), intent(inout) :: result
    logical, intent(out) :: success
    character(len=*), intent(out) :: message
    real(dp), intent(in), optional :: emission_scale, photo_temperature_override_ev
    type(field_line_input) :: fl_input, fl_input_gyro
    type(field_line_boundary_conditions) :: boundary, boundary_gyro
    integer(i32) :: electron_idx, ion_idx, photo_idx, side, status
    real(dp) :: x_r, zenith_density, unscaled_zenith_flux, surface_local_flux, gyro_ratio, sin_alpha
    character(len=5) :: requested_branch
    character(len=512) :: root_message
    logical :: photoelectron_active

    success = .false.
    message = ''
    call resolve_field_line_contact(app, x_r, side, success, message)
    if (.not. success) return
    success = .false.

    electron_idx = species_index(app, app%surface_current%electron_species)
    ion_idx = species_index(app, app%surface_current%ion_species)
    photoelectron_active = app%surface_current%photoelectron_source_scale > 0.0_dp
    associate (electron => app%particle_species(electron_idx), ion => app%particle_species(ion_idx))
      fl_input%radius_m = app%surface_current%field_line_radius_m
      fl_input%density_m3 = ion%number_density_m3
      fl_input%electron_temperature_ev = electron%temperature_k*k_boltzmann/qe
      fl_input%speed_mps = norm2(ion%drift_velocity)
      fl_input%ion_mass_kg = ion%m_particle
      fl_input%electron_mass_kg = electron%m_particle
    end associate
    if (photoelectron_active) then
      photo_idx = species_index(app, app%surface_current%photoelectron_species)
      fl_input%photo_temperature_ev = app%particle_species(photo_idx)%temperature_k*k_boltzmann/qe
      zenith_density = app%surface_current%photoelectron_source_scale*app%surface_current%photoelectron_ref_density_m3
      unscaled_zenith_flux = maxwellian_outward_flux(app, zenith_density, fl_input%photo_temperature_ev)
      fl_input%zenith_photo_flux_m2_s = unscaled_zenith_flux
      if (present(emission_scale)) fl_input%zenith_photo_flux_m2_s = unscaled_zenith_flux*max(0.0_dp, emission_scale)
      if (present(photo_temperature_override_ev)) then
        if (ieee_is_finite(photo_temperature_override_ev) .and. photo_temperature_override_ev > 0.0_dp) then
          fl_input%photo_temperature_ev = photo_temperature_override_ev
        end if
      end if
    else
      unscaled_zenith_flux = 0.0_dp
      fl_input%zenith_photo_flux_m2_s = 0.0_dp
      fl_input%photo_temperature_ev = 2.2_dp
    end if

    call evaluate_field_line_boundary( &
      fl_input, x_r, boundary, status, root_message, &
      transition=trim(app%surface_current%field_line_transition), &
      cone_angle_deg=app%surface_current%imf_cone_angle_deg, &
      side=side, &
      with_gyro=app%surface_current%field_line_gyro_escape &
      )
    if (status /= SHEATH_OK) then
      message = 'evaluate_field_line_boundary failed: '//trim(root_message)
      return
    end if

    sin_alpha = max(0.0_dp, sin(boundary%solar_elevation_deg*pi/180.0_dp))
    surface_local_flux = 0.0_dp
    if (photoelectron_active) surface_local_flux = unscaled_zenith_flux*sin_alpha

    if (app%surface_current%field_line_gyro_escape .and. boundary%gyro_escape_resolved .and. &
        fl_input%zenith_photo_flux_m2_s > 0.0_dp .and. boundary%geometric_escape_fraction > 0.0_dp .and. &
        boundary%magnetic_tilt_rad > 0.0_dp) then
      gyro_ratio = boundary%gyro_escape_fraction/boundary%geometric_escape_fraction
      if (abs(gyro_ratio - 1.0_dp) > 1.0e-12_dp) then
        fl_input_gyro = fl_input
        fl_input_gyro%zenith_photo_flux_m2_s = fl_input%zenith_photo_flux_m2_s*max(0.0_dp, gyro_ratio)
        call evaluate_field_line_boundary( &
          fl_input_gyro, x_r, boundary_gyro, status, root_message, &
          transition=trim(app%surface_current%field_line_transition), &
          cone_angle_deg=app%surface_current%imf_cone_angle_deg, &
          side=side, &
          with_gyro=.false. &
          )
        if (status /= SHEATH_OK) then
          message = 'evaluate_field_line_boundary (gyro_escape re-solve) failed: '//trim(root_message)
          return
        end if
        boundary_gyro%gyro_escape_resolved = .true.
        boundary_gyro%gyro_escape_fraction = boundary%gyro_escape_fraction
        boundary_gyro%geometric_escape_fraction = boundary%geometric_escape_fraction
        boundary = boundary_gyro
      end if
    end if

    requested_branch = fixed_branch_name(app%surface_current%fixed_reservoir_branch)
    if (requested_branch /= 'auto' .and. trim(boundary%branch) /= trim(requested_branch)) then
      message = 'field_line boundary resolved branch "'//trim(boundary%branch)//'" instead of requested "'// &
                trim(requested_branch)//'".'
      return
    end if

    if (.not. allocated(result%species)) call allocate_closure_channels(app, result)
    result%model = 'fixed_reservoir'
    call finish_outer_closure(app, field_line_plane(app, boundary, surface_local_flux), result, success, message, cell)
    if (.not. success) return
    if (photoelectron_active) then
      result%outer_photoelectron_flux_m2_s = boundary%source_flux_m2_s
      result%outer_photoelectron_mean_energy_ev = fl_input%photo_temperature_ev
    else
      result%outer_photoelectron_flux_m2_s = 0.0_dp
      result%outer_photoelectron_mean_energy_ev = 0.0_dp
    end if
  end subroutine evaluate_field_line_boundary_closure

  !> 観測した H 外向き流出（または暗面のゼロ流出）で磁力線移流モデルの境界条件を更新する。
  !! 昼側では観測した透過率で zenith_photo_flux_m2_s をスケーリングして再解法し、夜側・暗面ではそのまま Type C を保つ。
  subroutine solve_field_line_outflow_closure( &
    app, outer_flux_m2_s, outer_mean_energy_ev, outer_spectrum_m2_s, cell, result, success, message &
    )
    type(app_config), intent(in) :: app
    real(dp), intent(in) :: outer_flux_m2_s, outer_mean_energy_ev
    real(dp), intent(in) :: outer_spectrum_m2_s(outflow_spectrum_bins)
    type(irradiation_cell_contract_type), intent(in) :: cell
    type(surface_current_model_result_type), intent(out) :: result
    logical, intent(out) :: success
    character(len=*), intent(out) :: message
    integer(i32) :: photo_idx, side
    real(dp) :: x_r, cone_rad, s, sin_alpha, photo_temp_ev, zenith_density, local_emission, scale

    success = .false.
    message = ''
    call resolve_field_line_contact(app, x_r, side, success, message)
    if (.not. success) return
    success = .false.
    scale = 0.0_dp
    if (app%surface_current%photoelectron_source_scale > 0.0_dp) then
      cone_rad = app%surface_current%imf_cone_angle_deg*pi/180.0_dp
      s = sqrt((1.0_dp - x_r)*(1.0_dp + x_r))
      sin_alpha = max(0.0_dp, -(x_r*sin(cone_rad) + real(side, dp)*s*cos(cone_rad)))
      photo_idx = species_index(app, app%surface_current%photoelectron_species)
      photo_temp_ev = app%particle_species(photo_idx)%temperature_k*k_boltzmann/qe
      zenith_density = app%surface_current%photoelectron_source_scale*app%surface_current%photoelectron_ref_density_m3
      local_emission = maxwellian_outward_flux(app, zenith_density, photo_temp_ev)*sin_alpha
      if (local_emission > 0.0_dp .and. ieee_is_finite(outer_flux_m2_s) .and. outer_flux_m2_s >= 0.0_dp) then
        scale = min(1.0_dp, outer_flux_m2_s/local_emission)
      end if
    end if
    call evaluate_field_line_boundary_closure(app, cell, result, success, message, emission_scale=scale, &
                                              photo_temperature_override_ev=outer_mean_energy_ev)
    if (.not. success) return
    result%outer_photoelectron_flux_m2_s = outer_flux_m2_s
    result%outer_photoelectron_mean_energy_ev = outer_mean_energy_ev
    result%outer_photoelectron_spectrum_m2_s = outer_spectrum_m2_s
  end subroutine solve_field_line_outflow_closure

  !> sheath-model の field_line_boundary_conditions を BEACH のモデル非依存 outer_plane_type へ写す。
  !! 流入電子は exterior_inflow（端のエネルギー表）、イオンは ion_streams(1) の流束・面法線速度・斜め接線速度を渡す。
  function field_line_plane(app, boundary, surface_local_flux_m2_s) result(plane)
    type(app_config), intent(in) :: app
    type(field_line_boundary_conditions), intent(in) :: boundary
    real(dp), intent(in) :: surface_local_flux_m2_s
    type(outer_plane_type) :: plane
    integer(i32) :: ion_idx
    real(dp) :: ion_mass, v_n_sq, target_e_flux, e_scale

    ion_idx = species_index(app, app%surface_current%ion_species)
    ion_mass = app%particle_species(ion_idx)%m_particle

    plane%kinetic_contract = 'field_line_boundary_v1'
    plane%branch = boundary%branch
    plane%has_valley = trim(boundary%branch) == 'A'
    plane%plane_potential_v = boundary%phi_wall_v
    plane%plane_field_v_m = boundary%plane_field_v_m
    plane%electron_path_minimum_v = boundary%phi_min_v
    plane%ion_path_maximum_v = max(boundary%ion_streams(1)%entry_potential_v, boundary%phi_wall_v)
    plane%electron_reflection_potential_v = boundary%phi_min_v
    plane%electron_reservoir_density_m3 = boundary%ion_streams(1)%density_m3
    plane%ion_reservoir_density_m3 = boundary%ion_streams(1)%density_m3
    plane%electron_inward_flux_m2_s = boundary%electron_inward_flux_total_m2_s
    plane%ion_inward_flux_m2_s = boundary%ion_streams(1)%flux_m2_s

    v_n_sq = boundary%ion_streams(1)%normal_speed_mps**2 + &
             2.0_dp*qe*(boundary%ion_streams(1)%entry_potential_v - boundary%phi_wall_v)/ion_mass
    plane%ion_plane_speed_m_s = sqrt(max(0.0_dp, v_n_sq))
    plane%has_ion_tangential_velocity = .true.
    ! BEACH 局所系（x=東、y=北、z=上）では x = -(e_z x n) なので接線速度は -tangential_speed_mps。
    plane%ion_tangential_velocity_m_s = [-boundary%ion_streams(1)%tangential_speed_mps, 0.0_dp, 0.0_dp]

    plane%has_surface_emission_flux = .true.
    plane%surface_emission_flux_m2_s = surface_local_flux_m2_s
    plane%emitted_removed_flux_m2_s = boundary%escaping_flux_m2_s
    plane%emitted_return_flux_m2_s = max(0.0_dp, surface_local_flux_m2_s - boundary%escaping_flux_m2_s)

    allocate (plane%replaced_return_energy_edges_ev(0), plane%replaced_return_flux_m2_s(0))
    plane%exterior_inflow_energy_edges_ev = boundary%electron_inward_energy_edges_ev
    plane%exterior_inflow_flux_m2_s = boundary%electron_inward_flux_m2_s
    plane%exterior_inflow_use_target_count = .true.

    ! 深夜側 Poisson ファン等の離散 bin 表は root 収束残差・bin 離散化で ~5e-8 の電流差を持ち得る。
    ! 1e-5 以内の微小残差のみ電子流入表を一様に再規格化して表面電荷収支を厳密に閉じ、それ以上は fail-closed に委ねる。
    target_e_flux = plane%ion_inward_flux_m2_s + plane%emitted_removed_flux_m2_s
    if (target_e_flux > 0.0_dp .and. plane%electron_inward_flux_m2_s > 0.0_dp) then
      if (abs(plane%electron_inward_flux_m2_s - target_e_flux) <= 1.0e-5_dp*target_e_flux) then
        e_scale = target_e_flux/plane%electron_inward_flux_m2_s
        plane%exterior_inflow_flux_m2_s = plane%exterior_inflow_flux_m2_s*e_scale
        plane%electron_inward_flux_m2_s = target_e_flux
      end if
    end if
  end function field_line_plane

  !> 外部根と放出源の換算に使う電子質量 [kg]。ambient electron と PE の質量は同一（preflight が確認する）。
  real(dp) function surface_electron_mass(app) result(mass_kg)
    type(app_config), intent(in) :: app

    mass_kg = app%particle_species(species_index(app, app%surface_current%electron_species))%m_particle
  end function surface_electron_mass

  !> Maxwell 規格化密度 [m^-3] と温度 [eV] の半 Maxwell 源が境界を出る数流束 [1/(m^2 s)]（sheath-model の評価）。
  real(dp) function maxwellian_outward_flux(app, density_m3, temperature_ev) result(flux)
    type(app_config), intent(in) :: app
    real(dp), intent(in) :: density_m3, temperature_ev
    real(dp) :: escape, returning

    call emitted_fluxes(maxwellian_emission(density_m3, temperature_ev), surface_electron_mass(app), 0.0_dp, &
                        flux, escape, returning)
  end function maxwellian_outward_flux

  !> 静的closureの外部源（設定の表面放出）を受領値として記録する。PE・SEEのない closure では 0。
  subroutine record_outer_source(app, result, source_density_m3, source_temperature_ev)
    type(app_config), intent(in) :: app
    type(surface_current_model_result_type), intent(inout) :: result
    real(dp), intent(in) :: source_density_m3, source_temperature_ev

    result%outer_photoelectron_flux_m2_s = 0.0_dp
    result%outer_photoelectron_mean_energy_ev = 0.0_dp
    if (.not. (result%photoelectron_active .or. result%secondary_electron_species_idx > 0_i32)) return
    result%outer_photoelectron_flux_m2_s = maxwellian_outward_flux(app, source_density_m3, source_temperature_ev)
    result%outer_photoelectron_mean_energy_ev = source_temperature_ev
  end subroutine record_outer_source

  !> 外部根の面上条件から、表面放出を別に与えて species 別の固定電流targetと境界写像を作る。
  !!
  !! 外部シースが見る放出源と表面放出の差は、周期セル内で再吸収されたPEであり、return target に含まれる。
  !! 固定入射モデルで置き換えて戻す電子は上流電子の種で注入し、電子の吸収目標に加える。
  !! 横流れモデルでは、上流電子を端の分布の表から注入する（電子の吸収目標は根の流入束のまま）。
  subroutine finish_outer_closure(app, plane, result, success, message, cell)
    type(app_config), intent(in) :: app
    type(outer_plane_type), intent(in) :: plane
    type(surface_current_model_result_type), intent(inout) :: result
    logical, intent(out) :: success
    character(len=*), intent(out) :: message
    type(irradiation_cell_contract_type), intent(in) :: cell
    integer(i32) :: electron_idx, ion_idx, photo_idx, secondary_idx
    real(dp) :: area, budget_scale, budget_tolerance, replaced_flux, reflected_excess
    real(dp) :: surface_density_m3, surface_temperature_ev, emission_current_density, secondary_escape_density
    logical :: photoelectron_active, secondary_active, reflected_only, reflected_active, secondary_pinned

    success = .false.
    message = ''
    electron_idx = species_index(app, app%surface_current%electron_species)
    ion_idx = species_index(app, app%surface_current%ion_species)
    photoelectron_active = app%surface_current%photoelectron_source_scale > 0.0_dp
    secondary_active = len_trim(app%surface_current%secondary_electron_species) > 0
    ! PE も SEE もなく反射電子だけを外部源に数える構成。根の脱出・帰還は反射した上流電子のもの。
    reflected_active = app%surface_current%include_reflected_electrons .and. &
                       app%surface_current%outflow_refresh_batches > 0_i32
    reflected_only = reflected_active .and. .not. (photoelectron_active .or. secondary_active)
    secondary_idx = 0_i32
    if (secondary_active) secondary_idx = species_index(app, app%surface_current%secondary_electron_species)
    ! SEE の脱出の揺らぎを吸収する PE の帰還がなければ（PE なし、または放出電子の帰還 0 の Type C）、SEE の
    ! 帰還・脱出・放出を根に固定する。Type C では外部障壁がなく、根の帰還束は厳密に 0。
    secondary_pinned = secondary_active .and. &
                       (.not. photoelectron_active .or. .not. (plane%emitted_return_flux_m2_s > 0.0_dp))
    photo_idx = 0_i32
    if (photoelectron_active) photo_idx = species_index(app, app%surface_current%photoelectron_species)
    area = cell%wall_area(app%sim%box_min, app%sim%box_max)
    if (app%surface_current%has_reference_area_m2) area = app%surface_current%reference_area_m2
    if (.not. ieee_is_finite(area) .or. area <= 0.0_dp) then
      message = 'surface-current reference area must be finite and positive.'
      return
    end if

    result%outer_branch = plane%branch
    result%phi0_v = plane%plane_potential_v
    result%phi_m_v = plane%plane_potential_v
    if (plane%has_valley) result%phi_m_v = plane%electron_path_minimum_v
    result%upstream_negative_band_v = plane%upstream_negative_band_v
    result%upstream_field_deficit_v_m = plane%upstream_field_deficit_v_m
    result%ambient_electron_density_m3 = plane%electron_reservoir_density_m3
    if (plane%has_surface_emission_flux) then
      emission_current_density = qe*plane%surface_emission_flux_m2_s
    else
      call surface_photoelectron_source(app, surface_density_m3, surface_temperature_ev)
      emission_current_density = qe*maxwellian_outward_flux(app, surface_density_m3, surface_temperature_ev)
    end if
    replaced_flux = sum(plane%replaced_return_flux_m2_s)
    result%outer_replaced_return_flux_m2_s = replaced_flux
    result%electron_current_density_a_m2 = -qe*(plane%electron_inward_flux_m2_s + replaced_flux)
    result%ion_current_density_a_m2 = qe*plane%ion_inward_flux_m2_s
    result%photoelectron_emission_current_density_a_m2 = emission_current_density
    result%photoelectron_escape_current_density_a_m2 = 0.0_dp
    if (photoelectron_active .or. secondary_active .or. reflected_only) then
      result%photoelectron_escape_current_density_a_m2 = qe*plane%emitted_removed_flux_m2_s
    end if
    result%photoelectron_return_current_density_a_m2 = &
      result%photoelectron_escape_current_density_a_m2 - result%photoelectron_emission_current_density_a_m2
    ! In a monotone rarefaction or crossflow the wall-to-H source also contains wind electrons
    ! turning below H. With no SEE, escape above the entire PE current can only
    ! come from those electrons. Pin that excess to the wind, never to PE absorption.
    reflected_excess = 0.0_dp
    if ((plane%ion_plane_speed_m_s > 0.0_dp .or. &
         (plane%kinetic_contract == 'crossflow_edge_table_v1' .and. plane%branch == 'C')) .and. &
        photoelectron_active .and. .not. secondary_active) then
      reflected_excess = max(0.0_dp, result%photoelectron_return_current_density_a_m2)
      result%photoelectron_return_current_density_a_m2 = result%photoelectron_return_current_density_a_m2 - reflected_excess
    end if
    result%net_current_density_a_m2 = result%electron_current_density_a_m2 + &
                                      result%ion_current_density_a_m2 + &
                                      result%photoelectron_escape_current_density_a_m2
    if (.not. channels_valid()) return
    if (.not. surface_targets_assigned()) return
    call assign_kinetic_map()
    success = .true.
  contains

    !> 根の電流が有限で、符号が正しく、表面の正味電流が閉じていれば真。偽なら message に理由を入れる。
    logical function channels_valid() result(valid)
      valid = .false.
      if (.not. all(ieee_is_finite([ &
                                   result%electron_current_density_a_m2, result%ion_current_density_a_m2, &
                                   result%photoelectron_emission_current_density_a_m2, &
                                   result%photoelectron_escape_current_density_a_m2, &
                                   result%photoelectron_return_current_density_a_m2, result%net_current_density_a_m2 &
                                   ]))) then
        message = 'surface-current evaluation produced non-finite currents.'
        return
      end if
      if (.not. ieee_is_finite(result%ambient_electron_density_m3) .or. &
          result%ambient_electron_density_m3 <= 0.0_dp) then
        message = 'surface-current root produced an invalid upstream electron density.'
        return
      end if
      if (result%electron_current_density_a_m2 >= 0.0_dp .or. &
          result%ion_current_density_a_m2 <= 0.0_dp .or. &
          (.not. (secondary_active .or. reflected_only) .and. result%photoelectron_return_current_density_a_m2 > 0.0_dp) .or. &
          result%photoelectron_escape_current_density_a_m2 < 0.0_dp) then
        message = 'surface-current evaluation produced invalid channel signs.'
        return
      end if
      if (photoelectron_active) then
        if (result%photoelectron_emission_current_density_a_m2 <= 0.0_dp) then
          message = 'photoelectron closure requires a positive emission current.'
          return
        end if
      else if (.not. (secondary_active .or. reflected_only) .and. any([ &
                                                                      result%photoelectron_emission_current_density_a_m2, &
                                                                      result%photoelectron_escape_current_density_a_m2, &
                                                                      result%photoelectron_return_current_density_a_m2 &
                                                                      ] /= 0.0_dp)) then
        message = 'no-photoelectron closure produced a nonzero photoelectron current.'
        return
      end if
      budget_scale = max( &
                     abs(result%electron_current_density_a_m2), abs(result%ion_current_density_a_m2), &
                     abs(result%photoelectron_emission_current_density_a_m2), &
                     abs(result%photoelectron_escape_current_density_a_m2), &
                     abs(result%photoelectron_return_current_density_a_m2), tiny(1.0_dp) &
                     )
      budget_tolerance = sqrt(epsilon(1.0_dp))*budget_scale
      if (abs(result%net_current_density_a_m2) > budget_tolerance) then
        message = 'surface current budget does not close.'
        return
      end if
      valid = .true.
    end function channels_valid

    !> 種ごとの吸収・放出・脱出目標と closure フラグを設定する。PE（PE+SEE の Type A/B は SEE を escape partner に）、
    !! 根へ固定する SEE（PE なし、または Type C）、反射電子の経路、反射電子だけのときの電子固定。
    logical function surface_targets_assigned() result(assigned)
      assigned = .false.
      result%active = .true.
      result%reference_area_m2 = area
      result%electron_species_idx = electron_idx
      result%photoelectron_species_idx = photo_idx
      result%photoelectron_active = photoelectron_active
      result%secondary_electron_species_idx = secondary_idx
      result%species([electron_idx, ion_idx])%has_absorbed_target = .true.
      result%species(electron_idx)%absorbed_current_a = &
        checked_area_current(area, result%electron_current_density_a_m2)
      result%species(ion_idx)%absorbed_current_a = checked_area_current(area, result%ion_current_density_a_m2)
      if (photoelectron_active) then
        result%species(photo_idx)%has_absorbed_target = .true.
        result%species(photo_idx)%has_emission_target = .true.
        result%species(photo_idx)%has_escape_target = .true.
        result%species(photo_idx)%emission_current_a = &
          checked_area_current(area, result%photoelectron_emission_current_density_a_m2)
        if (secondary_pinned .or. reflected_excess > 0.0_dp) then
          ! Type C では放出電子が全て脱出する。PE は帰還 0・脱出 = 放出に固定し、残りの脱出束を SEE に充てる。
          result%species(photo_idx)%absorbed_current_a = 0.0_dp
          result%species(photo_idx)%escaped_particle_current_a = -result%species(photo_idx)%emission_current_a
        else
          ! 外部根の脱出束は PE+SEE 合算の値。SEE があれば、各バッチで追跡した SEE 脱出を差し引いた残りが
          ! PE の脱出目標になり、帰還目標はその値と PE 放出の差になる（bem_simulator_charge の固定電流 closure）。
          result%species(photo_idx)%absorbed_current_a = checked_area_current( &
                                                         area, result%photoelectron_escape_current_density_a_m2 - &
                                                         result%photoelectron_emission_current_density_a_m2 &
                                                         )
          ! Escaping particle current has the opposite sign to surface charging current.
          result%species(photo_idx)%escaped_particle_current_a = &
            -checked_area_current(area, result%photoelectron_escape_current_density_a_m2)
          if (secondary_active) result%species(photo_idx)%escape_partner_species = secondary_idx
        end if
      end if
      if (secondary_pinned) then
        ! PE がなければ根の脱出束・帰還束は全て SEE のもの。SEE の放出量は追跡した衝突で決まり根は予測しないが、
        ! 根に与えた外側源（追跡した H 外向き束の窓平均）へ放出の反作用電荷を揃え、帰還と脱出を根の値に固定して
        ! 表面収支を毎バッチ閉じる（bem_simulator_charge の固定電流 closure）。源 0 の初期根では反作用電荷を置かない。
        ! PE+SEE の Type C も同じで、SEE の取り分は根の脱出 − PE 放出（最初の更新前は 0）。
        if (.not. ieee_is_finite(plane%emitted_return_flux_m2_s) .or. plane%emitted_return_flux_m2_s < 0.0_dp) then
          message = 'SEE closure received an invalid emitted return flux.'
          return
        end if
        secondary_escape_density = result%photoelectron_escape_current_density_a_m2
        if (photoelectron_active) then
          secondary_escape_density = max(0.0_dp, secondary_escape_density - &
                                         result%photoelectron_emission_current_density_a_m2)
        end if
        result%species(secondary_idx)%has_absorbed_target = .true.
        result%species(secondary_idx)%has_emission_target = .true.
        result%species(secondary_idx)%has_escape_target = .true.
        result%species(secondary_idx)%emission_target_from_tracked_source = .true.
        result%species(secondary_idx)%absorbed_current_a = -checked_area_current(area, qe*plane%emitted_return_flux_m2_s)
        result%species(secondary_idx)%emission_current_a = checked_area_current( &
                                                           area, secondary_escape_density + qe*plane%emitted_return_flux_m2_s &
                                                           )
        result%species(secondary_idx)%escaped_particle_current_a = -checked_area_current(area, secondary_escape_density)
      end if
      if (reflected_excess > 0.0_dp) then
        result%species(electron_idx)%absorbed_current_a = &
          checked_area_current(area, result%electron_current_density_a_m2 + reflected_excess)
        result%species(electron_idx)%has_escape_target = .true.
        result%species(electron_idx)%escaped_particle_current_a = -checked_area_current(area, reflected_excess)
      else if (reflected_active .and. (photoelectron_active .or. secondary_active)) then
        ! 外部根の源にセル内で反射して H を抜けた上流電子を含めるとき、根の脱出・帰還は放出電子と反射電子の合算に
        ! 対する値になる。追跡した反射電子の脱出・帰還を放出電子側の目標から差し引き、脱出した反射電子は壁に届かない
        ! ので電子の吸収目標に足し戻す（bem_simulator_charge の固定電流 closure）。
        if (photoelectron_active .and. .not. secondary_pinned) then
          result%species(photo_idx)%reflected_electron_species = electron_idx
        else
          result%species(secondary_idx)%reflected_electron_species = electron_idx
        end if
        result%species(electron_idx)%absorbed_target_credits_tracked_escape = .true.
      else if (reflected_only) then
        ! PE も SEE もなければ、根の脱出束は全て反射して H を抜けた上流電子のもの。追跡した脱出で電子の目標を
        ! 動かすと、その揺らぎを吸収する種がなくセル総電荷が random walk する。電子の吸収を根の「流入 − 脱出」、
        ! 脱出を根の脱出に固定し（イオンと合わせて J=0 で毎バッチ閉じる）、反射電子のスペクトルは外部源へだけ渡す。
        result%species(electron_idx)%absorbed_current_a = checked_area_current( &
                                                          area, result%electron_current_density_a_m2 + &
                                                          result%photoelectron_escape_current_density_a_m2 &
                                                          )
        result%species(electron_idx)%has_escape_target = .true.
        result%species(electron_idx)%escaped_particle_current_a = &
          -checked_area_current(area, result%photoelectron_escape_current_density_a_m2)
      end if
      assigned = .true.
    end function surface_targets_assigned

    !> 外部シースを z-high 面の kinetic boundary map（流入写像・外部障壁・置き換えて戻す電子）と面の gauge へ縮約する。
    subroutine assign_kinetic_map()
      ! 1-D外部シースを、z-high interfaceに対するkinetic boundary mapへ縮約する。
      ! 経路の電位は面の電位とは別に越える電位で、谷のある根の電子は谷、それ以外は上流の0 V。流入写像の貯留部は上流の0 V。
      ! 横流れモデルでは面と内層の端の間の最低電位（A の谷、B の端、C の面）。
      result%kinetic_contract = plane%kinetic_contract
      result%kinetic_face = cell%wall_face
      result%species([electron_idx, ion_idx])%has_inflow_kinetic_map = .true.
      ! Zhao モデルの上流電子のMaxwellian密度は、壁で吸われて戻らない高速電子を見込んで無限遠の準中性から決まる。
      ! 設定の太陽風密度をそのまま電子源に使うと流入fluxが根の電子電流からずれる。固定入射モデルは設定の密度のまま。
      result%species(electron_idx)%inflow_reservoir_density_m3 = plane%electron_reservoir_density_m3
      result%species(ion_idx)%inflow_reservoir_density_m3 = plane%ion_reservoir_density_m3
      if (plane%ion_plane_speed_m_s > 0.0_dp) then
        result%species(ion_idx)%rarefaction_flux_m2_s = plane%ion_inward_flux_m2_s
        result%species(ion_idx)%rarefaction_speed_m_s = plane%ion_plane_speed_m_s
        if (plane%has_ion_tangential_velocity) then
          result%species(ion_idx)%has_inflow_tangential_velocity = .true.
          result%species(ion_idx)%inflow_tangential_velocity_m_s = plane%ion_tangential_velocity_m_s
        end if
        if (size(plane%exterior_inflow_flux_m2_s) == 0) then
          result%species(electron_idx)%rarefaction_flux_m2_s = plane%electron_inward_flux_m2_s
        end if
      end if
      ! 放出電子（PE・SEE）も上流電子と同じ外部障壁を通る。Zhao モデルでは障壁は経路の極値電位と同じで、
      ! 固定入射モデルの B_out・B_nw では無衝突シース内で折り返す最も低い電位（帯）になる。
      result%species([electron_idx, ion_idx])%has_outflow_kinetic_barrier = .true.
      result%species(electron_idx)%kinetic_path_potential_v = plane%electron_path_minimum_v
      result%species(electron_idx)%outflow_barrier_potential_v = plane%electron_reflection_potential_v
      result%species(ion_idx)%kinetic_path_potential_v = plane%ion_path_maximum_v
      result%species(ion_idx)%outflow_barrier_potential_v = plane%ion_path_maximum_v
      if (photoelectron_active) then
        result%species(photo_idx)%has_outflow_kinetic_barrier = .true.
        result%species(photo_idx)%outflow_barrier_potential_v = plane%electron_reflection_potential_v
      end if
      if (secondary_active) then
        result%species(secondary_idx)%has_outflow_kinetic_barrier = .true.
        result%species(secondary_idx)%outflow_barrier_potential_v = plane%electron_reflection_potential_v
      end if
      ! 障壁と脱出の間の外向き電子は外部モデルが吸収し、遠方エネルギーの表で置き換えた電子を上流電子の種で戻す。
      if (replaced_flux > 0.0_dp) then
        result%replaced_return_species = electron_idx
        result%replaced_return_energy_edges_ev = plane%replaced_return_energy_edges_ev
        result%replaced_return_flux_m2_s = plane%replaced_return_flux_m2_s
      end if
      ! 横流れモデルの上流電子は、外側の電場を受けて変わった端の分布から入る。貯留部の Maxwell 分布の代わりに
      ! 根の表で注入し、届く範囲は経路の最低電位と面の電位で決める（0 V で切らない）。
      if (size(plane%exterior_inflow_flux_m2_s) > 0) then
        result%exterior_inflow_species = electron_idx
        result%exterior_inflow_energy_edges_ev = plane%exterior_inflow_energy_edges_ev
        result%exterior_inflow_flux_m2_s = plane%exterior_inflow_flux_m2_s
        result%exterior_inflow_use_target_count = plane%exterior_inflow_use_target_count
      end if
      ! 外部障壁と流入写像は上流0 Vからの電位差なので、z-high面の平均電位を壁電位phi0へ固定する。
      ! 外部での横移動はセル幅よりはるかに大きいので、x/y周期セルでは戻り位置を面内一様にする。
      result%has_plane_gauge = .true.
      result%plane_gauge_potential_v = plane%plane_potential_v
      ! e_top_from_sheath は外部根の面直上の法線電場を零モードへ渡す。
      result%top_field_v_m = plane%plane_field_v_m
      result%outer_return_cell_uniform = cell%wall_tangents_periodic()
    end subroutine assign_kinetic_map
  end subroutine finish_outer_closure

  integer(i32) function species_index(app, species_key) result(index_value)
    type(app_config), intent(in) :: app
    character(len=*), intent(in) :: species_key
    integer(i32) :: idx

    index_value = 0_i32
    do idx = 1_i32, app%n_particle_species
      if (.not. app%particle_species(idx)%enabled) cycle
      if (trim(app%particle_species(idx)%species_key) /= trim(species_key)) cycle
      index_value = idx
      return
    end do
    error stop 'Surface current model species resolution failed: '//trim(species_key)
  end function species_index

  real(dp) function checked_area_current(area_m2, current_density_a_m2) result(current_a)
    real(dp), intent(in) :: area_m2, current_density_a_m2

    if (.not. all(ieee_is_finite([area_m2, current_density_a_m2])) .or. area_m2 <= 0.0_dp) then
      error stop 'Outer sheath surface-current target conversion received invalid input.'
    end if
    if (area_m2 > 1.0_dp .and. abs(current_density_a_m2) > huge(current_a)/area_m2) then
      error stop 'Outer sheath surface-current target conversion overflowed.'
    end if
    current_a = area_m2*current_density_a_m2
    if (.not. ieee_is_finite(current_a)) then
      error stop 'Outer sheath surface-current target conversion produced a non-finite current.'
    end if
    if (current_density_a_m2 /= 0.0_dp .and. current_a == 0.0_dp) then
      error stop 'Outer sheath surface-current target conversion underflowed.'
    end if
  end function checked_area_current

end module bem_surface_current_model
