!> 外部シース（zhao_stationary の Zhao モデル、fixed_reservoir の固定入射モデル）の放出源を、matching plane で
!! 観測した電子流出から定期的に解き直す弱連成。
!!
!! 周期セルは Debye 長よりはるかに小さいため、外部の 1-D シースから見ると一様な壁であり、
!! その壁が外部へ出す PE は H を外向きに通過した流出だけである。表面放出は設定値のまま保ち、
!! `outflow_refresh_batches` 個の accepted batch で数えた H 外向きの法線運動エネルギーのスペクトルを
!! 外部モデルの bin 放出源へ与えて零電流根を解き直す。セル内の加速や電位極小で H のスペクトルは
!! 表面放出の半 Maxwell 分布から変形するため、平均だけの半 Maxwell 分布へは縮約しない。
!! 総電荷は毎 batch の固定電流 target が浮遊条件へ拘束する。
module bem_zhao_outflow_refresh
  use, intrinsic :: iso_fortran_env, only: error_unit, output_unit
  use bem_irradiation_cell_contract, only: &
    irradiation_cell_contract_type, resolve_irradiation_cell_contract, irradiation_cell_ok
  use bem_kinds, only: dp, i32
  use bem_constants, only: qe, pi
  use bem_types, only: mesh_type, matching_plane_stats
  use bem_app_config, only: app_config
  use bem_string_utils, only: lower_ascii
  use bem_charge_ledger, only: finite_charge_sum
  use bem_surface_closure_contract, only: surface_closure_contract_type, species_closure_mode
  use bem_runtime_modes, only: closure_mode_escape_partner
  use bem_surface_current_model, only: surface_current_model_result_type, evaluate_surface_current_model, &
                                       solve_zhao_outflow_closure, refresh_zhao_outflow_closure, &
                                       solve_fixed_outflow_closure, refresh_fixed_outflow_closure, resolved_fixed_closure
  use sheath_model, only: sheath_matching_iteration, fixed_reservoir_matching_iteration
  use bem_mpi, only: mpi_context, mpi_is_root, mpi_allreduce_sum_real_dp_array
  use bem_outflow_spectrum, only: outflow_spectrum_bins
  use bem_sun_schedule, only: sun_schedule_active, night_capable
  implicit none
  private

  type, public :: zhao_outflow_refresh_type
    private
    logical :: active = .false.
    !> 固定入射モデル（fixed_reservoir）なら真、Zhao モデルなら偽。
    logical :: fixed_reservoir = .false.
    !> 日周の太陽で上流の入口速度・太陽高度（固定入射モデルでは遠方リザーバーの drift と入口速度）が動くとき、
    !! 更新ごとに外部根を今の設定で解き直す。
    logical :: rebuild_outer = .false.
    integer(i32) :: refresh_batches = 0_i32
    integer(i32) :: window_batches = 0_i32
    integer(i32) :: photo_idx = 0_i32
    integer(i32) :: secondary_idx = 0_i32
    !> 反射して H を抜けた上流電子を外部源に含めるときの電子 species（含めなければ 0）と、最後の窓のその束。
    integer(i32) :: reflected_idx = 0_i32
    real(dp) :: reflected_flux_m2_s = 0.0_dp
    ! Only the photoelectron component follows the projected illumination between observations.
    real(dp) :: pe_spectrum(outflow_spectrum_bins) = 0.0_dp
    real(dp) :: pe_energy_flux = 0.0_dp
    real(dp) :: projection = 0.0_dp
    real(dp) :: window_duration = 0.0_dp
    integer(i32) :: accepted_solves = 0_i32
    real(dp) :: photo_abs_charge = 0.0_dp
    real(dp) :: last_change = 0.0_dp
    !> 窓内の H 外向き通過数、その法線運動エネルギー和 [J]、表面放出数。raw weight 単位。
    !! group 1 = PE、2 = SEE、3 = 反射して H を抜けた上流電子。
    real(dp) :: window_moments(3, 3) = 0.0_dp
    !> 窓内の H 外向き通過数の法線運動エネルギー bin 別内訳。raw weight 単位。
    real(dp) :: window_spectrum(outflow_spectrum_bins, 3) = 0.0_dp
    type(irradiation_cell_contract_type) :: cell
    type(surface_current_model_result_type) :: state
    !> 外部根と、その放出源。更新は前回の根を初期値にする。使うのはモデルに応じてどちらか一方。
    type(sheath_matching_iteration) :: outer
    type(fixed_reservoir_matching_iteration) :: fixed_outer
  contains
    procedure :: initialize
    procedure :: is_active
    procedure :: prepare_sun
    procedure :: commit_batch
  end type zhao_outflow_refresh_type

contains

  !> 新規 run では設定の表面放出から解いた初期根から始め、再開では保存した外部源で根を再構成する。固定入射モデルの
  !! 外部根をまだ更新していない checkpoint は、新規 run と同じ初期根（表面から解いた解を面で評価した状態）から始める。
  !! 呼出し側が同じ設定の初期根（initial_model と、モデルに応じた外部解）を解き済みなら、解き直さずに使う。
  subroutine initialize(self, app, mesh, receipt, surface_closure, cell, initial_model, initial_outer, initial_fixed_outer)
    class(zhao_outflow_refresh_type), intent(out) :: self
    type(app_config), intent(in) :: app
    type(mesh_type), intent(in) :: mesh
    !> 外部シースの receipt。再開では保存した外部源を読み、初期化後は現在の外部状態を書く。
    type(matching_plane_stats), intent(inout) :: receipt
    type(surface_closure_contract_type), intent(inout) :: surface_closure
    type(irradiation_cell_contract_type), intent(in), optional :: cell
    type(surface_current_model_result_type), intent(in), optional :: initial_model
    type(sheath_matching_iteration), intent(in), optional :: initial_outer
    type(fixed_reservoir_matching_iteration), intent(in), optional :: initial_fixed_outer
    integer(i32) :: status
    character(len=256) :: message
    logical :: success

    self%fixed_reservoir = trim(lower_ascii(app%surface_current%model)) == 'fixed_reservoir'
    self%active = (trim(lower_ascii(app%surface_current%model)) == 'zhao_stationary' .or. self%fixed_reservoir) .and. &
                  app%surface_current%outflow_refresh_batches > 0_i32
    if (.not. self%active) then
      ! 外部根を更新しない run は、checkpoint に残る外部状態を引き継がない。
      receipt%state_valid = .false.
      return
    end if
    if (present(cell)) then
      self%cell = cell
    else
      call resolve_irradiation_cell_contract(app, self%cell, status, message)
      if (status /= irradiation_cell_ok) error stop trim(message)
    end if
    self%refresh_batches = app%surface_current%outflow_refresh_batches
    self%rebuild_outer = sun_schedule_active(app%sun)

    ! A checkpoint contains only the combined H spectrum. Restart a moving inlet from
    ! its current wall source because the separate PE contribution cannot be recovered.
    if (self%rebuild_outer .and. night_capable(app)) receipt%state_valid = .false.
    if (receipt%state_valid .and. self%fixed_reservoir .and. any(receipt%photoelectron_spectrum_m2_s > 0.0_dp)) then
      ! 更新後の外部源は観測スペクトル。符号から枝を決められない（A と B_out はどちらも谷を持つ）ので、保存した枝から
      ! 解き直す。
      if (len_trim(receipt%outer_branch) == 0) then
        error stop 'fixed_reservoir outflow refresh checkpoint has no matching_plane_branch.'
      end if
      call solve_fixed_outflow_closure( &
        app, receipt%photoelectron_outward_flux_m2_s, receipt%photoelectron_mean_normal_energy_ev, &
        receipt%outer_branch, self%state, success, message, receipt%photoelectron_spectrum_m2_s, self%cell, &
        self%fixed_outer &
        )
      if (.not. success) then
        error stop 'fixed_reservoir outflow refresh could not reconstruct the checkpoint outer state: '//trim(message)
      end if
      self%accepted_solves = receipt%iterations
      self%last_change = receipt%residual
      self%reflected_flux_m2_s = receipt%electron_outward_flux_m2_s
    else if (receipt%state_valid .and. .not. self%fixed_reservoir) then
      if (receipt%photoelectron_outward_flux_m2_s == 0.0_dp) then
        ! Before the first SEE-only refresh, the saved source is zero and the root is Type C.
        call evaluate_surface_current_model(app, self%state, self%cell, self%outer)
        success = .true.
      else if (any(receipt%photoelectron_spectrum_m2_s > 0.0_dp)) then
        call solve_zhao_outflow_closure( &
          app, receipt%photoelectron_outward_flux_m2_s, receipt%photoelectron_mean_normal_energy_ev, &
          branch_from_receipt(receipt), self%state, success, message, &
          outer_spectrum_m2_s=receipt%photoelectron_spectrum_m2_s, cell=self%cell, outer=self%outer &
          )
      else
        ! 外部根をまだ更新していない checkpoint の外部源は、表面放出の半 Maxwell 分布である。
        call solve_zhao_outflow_closure( &
          app, receipt%photoelectron_outward_flux_m2_s, receipt%photoelectron_mean_normal_energy_ev, &
          branch_from_receipt(receipt), self%state, success, message, &
          cell=self%cell, outer=self%outer &
          )
      end if
      if (.not. success) then
        error stop 'zhao_stationary outflow refresh could not reconstruct the checkpoint outer state: '// &
          trim(message)
      end if
      self%accepted_solves = receipt%iterations
      self%last_change = receipt%residual
      self%reflected_flux_m2_s = receipt%electron_outward_flux_m2_s
    else
      if (present(initial_model)) then
        self%state = initial_model
        if (present(initial_outer)) self%outer = initial_outer
        if (present(initial_fixed_outer)) self%fixed_outer = initial_fixed_outer
      else
        call evaluate_surface_current_model(app, self%state, self%cell, self%outer, self%fixed_outer, &
                                            self%cell%wall_height_above_mesh(mesh))
      end if
      self%accepted_solves = 1_i32
      self%last_change = 0.0_dp
    end if
    self%photo_idx = self%state%photoelectron_species_idx
    self%secondary_idx = self%state%secondary_electron_species_idx
    ! initialize は外部根を更新する run（outflow_refresh_batches>0）でだけ active になる。
    if (app%surface_current%include_reflected_electrons) self%reflected_idx = self%state%electron_species_idx
    if (self%photo_idx > 0_i32) self%photo_abs_charge = abs(app%particle_species(self%photo_idx)%q_particle)
    surface_closure = self%state%surface_closure_contract_type
    call stage_state( &
      self, receipt, finite_charge_sum(mesh%q_elem, 'zhao outflow refresh initial charge')/self%state%reference_area_m2 &
      )
  end subroutine initialize

  ! Change the inlet before sampling particles. Never combine a day and a night spectrum.
  subroutine prepare_sun(self, app, mesh, surface_closure, changed)
    class(zhao_outflow_refresh_type), intent(inout) :: self
    type(app_config), intent(in) :: app
    type(mesh_type), intent(in) :: mesh
    type(surface_closure_contract_type), intent(inout) :: surface_closure
    logical, intent(out) :: changed
    logical :: illuminated, switched, success
    type(surface_current_model_result_type) :: trial
    type(fixed_reservoir_matching_iteration) :: outer
    real(dp) :: projection, scale, spectrum(outflow_spectrum_bins), flux, energy
    character(len=256) :: message

    changed = .false.
    if (.not. self%active .or. .not. self%rebuild_outer .or. .not. night_capable(app)) return
    illuminated = app%surface_current%photoelectron_source_scale > 0.0_dp
    switched = (self%photo_idx > 0_i32) .neqv. illuminated
    if ((resolved_fixed_closure(app, self%cell) == 'rarefaction') .neqv. &
        (self%state%kinetic_contract == 'rarefaction_sonic_v1')) switched = .true.
    projection = max(0.0_dp, sin(app%surface_current%solar_elevation_deg*pi/180.0_dp))
    success = .false.
    if (.not. switched .and. any(self%state%outer_photoelectron_spectrum_m2_s > 0.0_dp)) then
      scale = 1.0_dp
      if (self%projection > 0.0_dp) scale = projection/self%projection
      spectrum = max(0.0_dp, self%state%outer_photoelectron_spectrum_m2_s - self%pe_spectrum) + scale*self%pe_spectrum
      flux = sum(spectrum)
      energy = self%state%outer_photoelectron_flux_m2_s*self%state%outer_photoelectron_mean_energy_ev
      energy = max(0.0_dp, energy - self%pe_energy_flux) + scale*self%pe_energy_flux
      if (flux > 0.0_dp) then
        ! 1 batch に太陽が動く角度はわずかなので、前の batch の根から始める。outflow_refresh_batches ごとの更新は
        ! 最初から探すので、根の選び方はそこで前の根によらない解に戻る。
        call solve_fixed_outflow_closure(app, flux, energy/flux, self%state%outer_branch, trial, success, message, &
                                         spectrum, self%cell, outer, previous=self%fixed_outer)
        if (.not. success) write (error_unit, '(a,a)') 'sun inlet: using current wall source: ', trim(message)
      end if
    end if
    if (success) then
      self%state = trial
      self%fixed_outer = outer
      self%pe_spectrum = scale*self%pe_spectrum
      self%pe_energy_flux = scale*self%pe_energy_flux
    else
      call evaluate_surface_current_model(app, self%state, self%cell, fixed_outer=outer, &
                                          plane_height_m=self%cell%wall_height_above_mesh(mesh), previous=self%fixed_outer)
      self%fixed_outer = outer
      self%pe_spectrum = 0.0_dp
      self%pe_energy_flux = 0.0_dp
      self%reflected_flux_m2_s = 0.0_dp
    end if
    self%projection = projection
    if (switched) then
      self%window_batches = 0_i32
      self%window_moments = 0.0_dp
      self%window_spectrum = 0.0_dp
      self%window_duration = 0.0_dp
    end if
    self%photo_idx = self%state%photoelectron_species_idx
    if (self%photo_idx > 0) self%photo_abs_charge = abs(app%particle_species(self%photo_idx)%q_particle)
    self%accepted_solves = self%accepted_solves + 1_i32
    surface_closure = self%state%surface_closure_contract_type
    changed = .true.
  end subroutine prepare_sun

  logical function is_active(self) result(active)
    class(zhao_outflow_refresh_type), intent(in) :: self
    active = self%active
  end function is_active

  !> accepted batch の H 通過モーメントを窓へ加え、窓が満ちたら外部根を解き直して次 batch の closure を返す。
  subroutine commit_batch( &
    self, app, mesh, mpi_ctx, moments_thread, emission_reaction_charge, fixed_escape_closed_charge, &
    fixed_escape_unclosed_charge, batch_idx, receipt, surface_closure, refreshed &
    )
    class(zhao_outflow_refresh_type), intent(inout) :: self
    type(app_config), intent(in) :: app
    type(mesh_type), intent(in) :: mesh
    type(mpi_context), intent(in) :: mpi_ctx
    real(dp), intent(in) :: moments_thread(:, :, :)
    !> 固定電流closureがrank合計した種ごとの表面放出の反作用電荷（raw）。
    real(dp), intent(in) :: emission_reaction_charge(:)
    !> 固定電流closureが脱出目標の調整で収支に組み込んだ電荷と、組み込めなかった電荷（帯電符号の大きさ、0 以上）。
    real(dp), intent(in) :: fixed_escape_closed_charge(:), fixed_escape_unclosed_charge(:)
    integer(i32), intent(in) :: batch_idx
    !> 候補 batch の外部シース receipt。
    type(matching_plane_stats), intent(inout) :: receipt
    type(surface_closure_contract_type), intent(inout) :: surface_closure
    logical, intent(out) :: refreshed
    type(surface_current_model_result_type) :: trial
    type(sheath_matching_iteration) :: rebuilt_outer
    type(fixed_reservoir_matching_iteration) :: rebuilt_fixed_outer
    real(dp) :: batch_moments(3, 3), transmission, outer_flux, outer_energy_ev, displacement
    real(dp) :: photo_flux, secondary_flux, reflected_flux, attributed_secondary_current, total_escape_current
    real(dp) :: packed_values(3*(2 + outflow_spectrum_bins)), denominator, area
    integer :: group, idx
    real(dp) :: batch_values(2 + outflow_spectrum_bins, 3), outer_spectrum(outflow_spectrum_bins)
    character(len=1024) :: message
    character(len=:), allocatable :: label
    logical :: success

    refreshed = .false.
    if (.not. self%active) return
    area = self%state%reference_area_m2
    batch_values = 0.0_dp
    batch_moments = 0.0_dp
    do group = 1, 3
      select case (group)
      case (1)
        idx = self%photo_idx
      case (2)
        idx = self%secondary_idx
      case default
        idx = self%reflected_idx
      end select
      if (idx == 0) cycle
      batch_values(1:2, group) = sum(moments_thread(1:2, idx, :), dim=2)
      batch_values(3:, group) = sum(moments_thread(5:, idx, :), dim=2)
    end do
    packed_values = reshape(batch_values, [size(packed_values)])
    call mpi_allreduce_sum_real_dp_array(mpi_ctx, packed_values)
    batch_values = reshape(packed_values, shape(batch_values))
    batch_moments(1:2, :) = batch_values(1:2, :)
    if (self%photo_idx > 0) then
      batch_moments(3, 1) = emission_reaction_charge(self%photo_idx)/self%photo_abs_charge
    end if
    self%window_moments = self%window_moments + batch_moments
    self%window_spectrum = self%window_spectrum + batch_values(3:, :)
    self%window_batches = self%window_batches + 1_i32
    self%window_duration = self%window_duration + app%sim%batch_duration
    if (self%window_batches >= self%refresh_batches) then
      photo_flux = 0.0_dp
      secondary_flux = self%window_moments(1, 2)/(area*self%window_duration)
      ! セル内で反射して H を抜けた上流電子。外部モデルから見れば由来に関わらず境界からの放出電子である。
      reflected_flux = self%window_moments(1, 3)/(area*self%window_duration)
      transmission = 0.0_dp
      if (self%window_moments(3, 1) > 0.0_dp) then
        transmission = self%window_moments(1, 1)/self%window_moments(3, 1)
        photo_flux = transmission*self%state%photoelectron_emission_current_density_a_m2/qe
      end if
      label = 'zhao'
      if (self%fixed_reservoir) label = 'fixed_reservoir'
      outer_flux = photo_flux + secondary_flux + reflected_flux
      if (outer_flux > 0.0_dp) then
        outer_spectrum = 0.0_dp
        outer_energy_ev = 0.0_dp
        if (photo_flux > 0.0_dp) then
          outer_spectrum = photo_flux*self%window_spectrum(:, 1)/sum(self%window_spectrum(:, 1))
          outer_energy_ev = photo_flux*self%window_moments(2, 1)/(self%window_moments(1, 1)*qe)
        end if
        if (secondary_flux > 0.0_dp) then
          outer_spectrum = outer_spectrum + secondary_flux*self%window_spectrum(:, 2)/sum(self%window_spectrum(:, 2))
          outer_energy_ev = outer_energy_ev + secondary_flux*self%window_moments(2, 2)/(self%window_moments(1, 2)*qe)
        end if
        if (reflected_flux > 0.0_dp) then
          outer_spectrum = outer_spectrum + reflected_flux*self%window_spectrum(:, 3)/sum(self%window_spectrum(:, 3))
          outer_energy_ev = outer_energy_ev + reflected_flux*self%window_moments(2, 3)/(self%window_moments(1, 3)*qe)
        end if
        outer_energy_ev = outer_energy_ev/outer_flux
        if (self%fixed_reservoir .and. self%rebuild_outer) then
          ! 遠方リザーバーの電子 drift とイオンの入口速度（太陽風の法線成分）は app が持つ今の太陽で変わる。前回の根は
          ! 別のリザーバーの解なので初期値にせず、今の枝を先に試して解き直す（設定で枝を明示したらその枝だけ）。
          call solve_fixed_outflow_closure( &
            app, outer_flux, outer_energy_ev, self%state%outer_branch, trial, success, message, outer_spectrum, &
            self%cell, rebuilt_fixed_outer &
            )
          if (success) self%fixed_outer = rebuilt_fixed_outer
        else if (self%fixed_reservoir) then
          call refresh_fixed_outflow_closure( &
            app, self%fixed_outer, outer_flux, outer_energy_ev, outer_spectrum, self%cell, trial, success, message &
            )
        else if (self%rebuild_outer) then
          ! 外部根の上流状態（太陽風の法線入口速度、太陽高度）は app が持つ今の太陽で変わる。前回の根は別の上流状態の
          ! 解なので初期値にせず、前回の branch を先に試して解き直す。
          call solve_zhao_outflow_closure( &
            app, outer_flux, outer_energy_ev, self%state%outer_branch(1:1), trial, success, message, &
            outer_spectrum_m2_s=outer_spectrum, cell=self%cell, outer=rebuilt_outer &
            )
          if (success) self%outer = rebuilt_outer
        else
          call refresh_zhao_outflow_closure( &
            app, self%outer, outer_flux, outer_energy_ev, outer_spectrum, self%cell, trial, success, message &
            )
        end if
        if (success) then
          denominator = self%state%outer_photoelectron_flux_m2_s
          if (denominator <= 0.0_dp) denominator = outer_flux
          self%last_change = abs(outer_flux - self%state%outer_photoelectron_flux_m2_s)/denominator
          denominator = self%state%outer_photoelectron_mean_energy_ev
          if (denominator <= 0.0_dp) denominator = outer_energy_ev
          self%last_change = max(self%last_change, &
                                 abs(outer_energy_ev - self%state%outer_photoelectron_mean_energy_ev)/denominator)
          self%state = trial
          if (self%rebuild_outer .and. night_capable(app)) then
            self%pe_spectrum = 0.0_dp
            self%pe_energy_flux = 0.0_dp
            if (photo_flux > 0.0_dp) then
              self%pe_spectrum = photo_flux*self%window_spectrum(:, 1)/sum(self%window_spectrum(:, 1))
              self%pe_energy_flux = photo_flux*self%window_moments(2, 1)/(self%window_moments(1, 1)*qe)
            end if
          end if
          self%accepted_solves = self%accepted_solves + 1_i32
          self%reflected_flux_m2_s = reflected_flux
          surface_closure = self%state%surface_closure_contract_type
          refreshed = .true.
          if (mpi_is_root(mpi_ctx)) then
            write (output_unit, '(a,i0,a,a,4(a,es13.5))', advance='no') &
              label//' outflow refresh: batch=', batch_idx, ' branch=', trim(self%state%outer_branch), &
              ' transmission=', transmission, ' mean_normal_energy_eV=', outer_energy_ev, &
              ' phi0_V=', self%state%phi0_v, ' relative_change=', self%last_change
            if (self%fixed_reservoir) then
              write (output_unit, '(a,es13.5)', advance='no') &
                ' replaced_return_flux_m2_s=', self%state%outer_replaced_return_flux_m2_s
            end if
            if (self%reflected_idx > 0_i32) then
              denominator = 0.0_dp
              if (self%window_moments(1, 3) > 0.0_dp) denominator = self%window_moments(2, 3)/(self%window_moments(1, 3)*qe)
              write (output_unit, '(2(a,es13.5))', advance='no') &
                ' reflected_flux_m2_s=', reflected_flux, ' reflected_mean_normal_energy_eV=', denominator
            end if
            write (output_unit, '(a)') ''
            flush (output_unit)
          end if
        else if (mpi_is_root(mpi_ctx)) then
          write (error_unit, '(a,i0,a,es24.16,a,es24.16,a)') &
            'WARNING: '//label//' outflow refresh kept the previous outer state: batch=', batch_idx, &
            ', outer_flux_m2_s=', outer_flux, ', mean_normal_energy_eV=', outer_energy_ev, &
            ': '//trim(message)
          flush (error_unit)
        end if
      else if (night_capable(app) .and. self%photo_idx == 0) then
        ! A zero-source C solution is physical on the dark side.
        if (self%state%outer_photoelectron_flux_m2_s > 0.0_dp) then
          call evaluate_surface_current_model(app, self%state, self%cell, fixed_outer=self%fixed_outer, &
                                              plane_height_m=self%cell%wall_height_above_mesh(mesh))
          self%accepted_solves = self%accepted_solves + 1_i32
          self%reflected_flux_m2_s = 0.0_dp
          surface_closure = self%state%surface_closure_contract_type
        end if
        refreshed = .true.
      else if (mpi_is_root(mpi_ctx)) then
        write (error_unit, '(a,i0)') &
          'WARNING: '//label//' outflow refresh observed no surface-electron outflow; kept the previous outer state: '// &
          'batch=', &
          batch_idx
        flush (error_unit)
      end if
      self%window_moments = 0.0_dp
      self%window_spectrum = 0.0_dp
      self%window_batches = 0_i32
      self%window_duration = 0.0_dp
    end if

    ! このバッチの SEE 脱出のうち根の脱出束に充てた割合と、収支に組み込めなかった残差を同じ receipt に出す。
    receipt%secondary_share = 0.0_dp
    receipt%secondary_budget_residual_a_m2 = 0.0_dp
    if (self%secondary_idx > 0) then
      total_escape_current = self%state%photoelectron_escape_current_density_a_m2
      if (self%photo_idx > 0) then
        if (species_closure_mode(self%state, self%photo_idx, .false.) == closure_mode_escape_partner) then
          ! PE の脱出・帰還目標が差し引いた SEE 脱出。根の脱出束を超えた分は差し引けず、収支に残る。
          attributed_secondary_current = fixed_escape_closed_charge(self%photo_idx)/(area*app%sim%batch_duration)
          receipt%secondary_budget_residual_a_m2 = &
            fixed_escape_unclosed_charge(self%photo_idx)/(area*app%sim%batch_duration)
        else
          ! Type C では SEE を根へ固定する。根の脱出束のうち SEE の脱出目標に載せた分が SEE の取り分。
          attributed_secondary_current = fixed_escape_closed_charge(self%secondary_idx)/(area*app%sim%batch_duration)
          receipt%secondary_budget_residual_a_m2 = &
            fixed_escape_unclosed_charge(self%secondary_idx)/(area*app%sim%batch_duration)
        end if
        if (total_escape_current > 0.0_dp) then
          receipt%secondary_share = min(1.0_dp, attributed_secondary_current/total_escape_current)
        end if
      else
        ! PE がなければ根の脱出束は全て SEE のもの。SEE の放出がなく目標を載せられなかった分だけが収支に残る。
        receipt%secondary_share = 1.0_dp
        receipt%secondary_budget_residual_a_m2 = &
          fixed_escape_unclosed_charge(self%secondary_idx)/(area*app%sim%batch_duration)
      end if
    end if
    displacement = finite_charge_sum(mesh%q_elem, 'zhao outflow refresh committed charge')/area
    call stage_state(self, receipt, displacement)
  end subroutine commit_batch

  !> 現在の外部状態を matching-plane state として保存し、履歴・summary・checkpoint へ渡す。
  subroutine stage_state(self, receipt, displacement)
    type(zhao_outflow_refresh_type), intent(in) :: self
    type(matching_plane_stats), intent(inout) :: receipt
    real(dp), intent(in) :: displacement
    real(dp) :: escape_flux, return_flux, access_potential

    access_potential = self%state%species(self%state%electron_species_idx)%kinetic_path_potential_v
    escape_flux = self%state%photoelectron_escape_current_density_a_m2/qe
    return_flux = max(0.0_dp, self%state%outer_photoelectron_flux_m2_s - escape_flux)
    escape_flux = self%state%outer_photoelectron_flux_m2_s - return_flux
    receipt%state_valid = .true.
    receipt%displacement_c_m2 = displacement
    receipt%phi_v = self%state%phi0_v
    receipt%electron_inward_flux_m2_s = -self%state%electron_current_density_a_m2/qe
    receipt%ion_inward_flux_m2_s = self%state%ion_current_density_a_m2/qe
    receipt%electron_access_potential_v = access_potential
    receipt%photoelectron_barrier_potential_v = &
      self%state%species(self%state%electron_species_idx)%outflow_barrier_potential_v
    receipt%photoelectron_outward_flux_m2_s = self%state%outer_photoelectron_flux_m2_s
    receipt%photoelectron_mean_normal_energy_ev = self%state%outer_photoelectron_mean_energy_ev
    ! 外部源に含めた反射上流電子の H 外向き束（含めなければ 0）。
    receipt%electron_outward_flux_m2_s = self%reflected_flux_m2_s
    receipt%photoelectron_spectrum_m2_s = self%state%outer_photoelectron_spectrum_m2_s
    receipt%photoelectron_return_flux_m2_s = return_flux
    receipt%photoelectron_escape_flux_m2_s = escape_flux
    receipt%iterations = self%accepted_solves
    receipt%residual = self%last_change
    receipt%outer_branch = self%state%outer_branch
  end subroutine stage_state

  !> 保存した経路電位と壁電位の符号から Zhao branch を復元する。
  pure character(len=1) function branch_from_receipt(receipt) result(branch)
    type(matching_plane_stats), intent(in) :: receipt

    if (receipt%electron_access_potential_v < 0.0_dp) then
      branch = 'A'
    else if (receipt%phi_v >= 0.0_dp) then
      branch = 'B'
    else
      branch = 'C'
    end if
  end function branch_from_receipt

end module bem_zhao_outflow_refresh
