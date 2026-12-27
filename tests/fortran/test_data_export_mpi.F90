!> `[export]` で渡した表面の状態を、同じ job の最後の rank が受け手になって BEACH の結果と照合する。
!! 受け手は一様な電場と磁場も与える。結果は、同じ場を batch ごとに設定へ書いた計算と一致する。
!! 残りの rank が BEACH を実行する。MPI なしの build では、起動しないことだけを表示して終わる。
program test_data_export_mpi
#ifdef USE_MPI
  use, intrinsic :: iso_c_binding, only: c_double, c_int64_t
  use bem_kinds, only: dp, i32
  use bem_types, only: mesh_type, sim_stats
  use bem_mpi, only: mpi_context, mpi_initialize, mpi_shutdown, mpi_is_root, mpi_world_barrier, &
                     mpi_allreduce_sum_real_dp_array, mpi_allreduce_sum_i32_scalar
  use bem_app_config, only: app_config, default_app_config, load_app_config, build_mesh_from_config, &
                            seed_particles_from_config
  use bem_data_export, only: data_export_type
  use bem_data_export_config, only: ctca_export, surface_columns
  use bem_run_outputs, only: run_outputs_type
  use bem_simulator, only: run_absorption_insulator
  use cotocoa, only: ctca_context, ctca_message, COTOCOA_INPUT
  use test_support, only: test_init, test_begin, test_end, test_summary, assert_true, assert_equal_i32, &
                          assert_close_dp, assert_allclose_1d, delete_file_if_exists
  implicit none

  character(len=*), parameter :: config_path = 'test_data_export_mpi_tmp.toml'
  integer(i32), parameter :: nelem = 18_i32, batches = 5_i32
  real(dp), parameter :: batch_duration = 2.0e-6_dp

  !> 受け手に届いたもの。port ごとに、最後に届いた値と届いた数。
  type :: frames_type
    integer(i32) :: surface_count = 0_i32, total_count = 0_i32, selected_rows = 0_i32
    real(dp) :: first_charge(nelem) = -1.0_dp, charge(nelem) = 0.0_dp, charge_density(nelem) = 0.0_dp
    real(dp) :: total(0:batches) = 0.0_dp, lowest_potential = 0.0_dp
    !> 場を尋ねられた step の並びと、そのときまでに届いていた電荷の合計の step。
    integer(i32) :: electric_steps(0:9) = -1_i32, magnetic_steps(0:9) = -1_i32, seen_steps(0:9) = -1_i32
    integer(i32) :: electric_count = 0_i32, magnetic_count = 0_i32
    logical :: times_agree = .true.
  end type frames_type

  !> `world` は job 全体、`mpi` は `[export]` を開いた後の BEACH だけの communicator。
  type(mpi_context) :: world, mpi
  type(app_config) :: app
  type(ctca_export) :: table
  type(data_export_type) :: data_export
  type(mesh_type) :: mesh
  type(sim_stats) :: stats
  type(run_outputs_type) :: outputs
  type(frames_type) :: frames
  logical :: is_viewer
  real(dp) :: final_charge(nelem), final_density(nelem), reference_charge(nelem), undriven_charge(nelem), last_e(3)
  integer(i32) :: beach_ranks

  call mpi_initialize(world)
  if (world%size < 2_i32) error stop 'test_data_export_mpi needs at least 2 ranks: BEACH and the viewer'
  if (mpi_is_root(world)) call write_config()
  call mpi_world_barrier(world)
  call default_app_config(app)
  call load_app_config(config_path, app, table)
  call mpi_world_barrier(world)
  if (mpi_is_root(world)) call delete_file_if_exists(config_path)

  is_viewer = world%rank == world%size - 1_i32
  final_charge = 0.0_dp
  final_density = 0.0_dp
  reference_charge = 0.0_dp
  undriven_charge = 0.0_dp
  last_e = 0.0_dp
  beach_ranks = 0_i32
  if (is_viewer) then
    ! 主プログラムの変数は引数で渡す。ifx の -qopenmp では、内部手続きから直接見ると別の実体になる。
    call receive_frames(table, frames)
  else
    mpi = world
    call data_export%open(table, mpi)
    if (mpi_is_root(mpi)) beach_ranks = mpi%size
    call build_mesh_from_config(app, mesh)
    call seed_particles_from_config(app, mpi=mpi)
    call data_export%define_mesh(mesh, mpi)
    call data_export%define_external_fields(magnetic=.true.)
    call run_absorption_insulator(mesh, app, stats, mpi=mpi, outputs=outputs, data_export=data_export)
    call run_with_configured_fields(app, mpi, 1.0_dp, reference_charge)
    call run_with_configured_fields(app, mpi, 0.0_dp, undriven_charge)
    if (mpi_is_root(mpi)) then
      final_charge = mesh%q_elem
      final_density = mesh%q_elem/mesh%panel_area
      last_e = outputs%summary_identity%prescribed_e
    end if
    call data_export%close()
  end if
  call mpi_allreduce_sum_real_dp_array(world, final_charge)
  call mpi_allreduce_sum_real_dp_array(world, final_density)
  call mpi_allreduce_sum_real_dp_array(world, reference_charge)
  call mpi_allreduce_sum_real_dp_array(world, undriven_charge)
  call mpi_allreduce_sum_real_dp_array(world, last_e)
  call mpi_allreduce_sum_i32_scalar(world, beach_ranks)

  if (is_viewer) then
    call test_init(6)
    call test_begin('beach_keeps_the_other_ranks')
    call assert_equal_i32(beach_ranks, world%size - 1_i32, 'BEACH must compute on every rank but the viewer')
    call test_end()

    call test_begin('surface_rows_hold_the_state_of_the_batch')
    call assert_equal_i32(frames%surface_count, 3_i32, 'every = 2 must send the initial state and the batches 2 and 4')
    call assert_true(all(frames%first_charge == 0.0_dp), 'step 0 must be the state before the first batch')
    call assert_true(any(frames%charge < 0.0_dp), 'the elements must have collected charge')
    call assert_true( &
      frames%selected_rows > 0_i32 .and. frames%selected_rows < nelem, 'a condition must select a part of the rows' &
      )
    call test_end()

    call test_begin('element_grids_agree_with_the_result')
    call assert_equal_i32(frames%total_count, batches + 1_i32, 'the sum of the charge must arrive for every batch')
    call assert_allclose_1d(frames%charge_density, final_density, 0.0_dp, 'charge density after the last batch')
    call assert_close_dp( &
      frames%total(batches), sum(final_charge), 1.0e-12_dp*abs(sum(final_charge)), 'sum of the charge' &
      )
    call test_end()

    call test_begin('potential_is_evaluated_for_the_connection')
    ! 一様な電場の電位を除くと、電子が当たった面の電位は負になる。
    call build_mesh_from_config(app, mesh)
    call assert_true( &
      frames%lowest_potential < minval(-matmul(last_e, mesh%centers)), 'an electron beam must charge the surface negatively' &
      )
    call test_end()

    call test_begin('fields_are_asked_for_the_batch_that_uses_them')
    call assert_equal_i32(frames%electric_count, 3_i32, 'every = 2 must ask for the steps 0, 2 and 4')
    call assert_true(all(frames%electric_steps(0:2) == [0_i32, 2_i32, 4_i32]), 'steps of e0')
    call assert_equal_i32(frames%magnetic_count, batches, 'b0 must be asked for every batch')
    call assert_true(all(frames%magnetic_steps(0:batches - 1_i32) == [1_i32, 2_i32, 3_i32, 4_i32, 5_i32]), 'steps of b0')
    call assert_true( &
      all(frames%seen_steps(0:batches - 1_i32) == [0_i32, 1_i32, 2_i32, 3_i32, 4_i32]), &
      'the program must have seen the state after the batch before' &
      )
    call assert_true(frames%times_agree, 'the time must be the step times the batch duration')
    call test_end()

    call test_begin('given_fields_act_like_configured_ones')
    call assert_allclose_1d( &
      final_charge, reference_charge, 1.0e-12_dp*maxval(abs(final_charge)), 'charge with the fields in the configuration' &
      )
    call assert_true( &
      maxval(abs(final_charge - undriven_charge)) > 0.1_dp*maxval(abs(final_charge)), 'the given fields must move the electrons' &
      )
    call assert_allclose_1d( &
      last_e, app%sim%e0 + electric_given(4_i32), 1.0e-14_dp, 'the summary must have the field of the last batch' &
      )
    call test_end()
    call test_summary()
  end if
  call mpi_shutdown(world)

contains

  !> 受け手が step ごとに与える電場 [V/m] と磁場 [T]。電子の落ちる位置が要素の大きさほど動く。
  pure function electric_given(step) result(field)
    integer(i32), intent(in) :: step
    real(dp) :: field(3)
    field = [-3.0_dp, 0.0_dp, 0.5_dp]*real(step, dp)
  end function electric_given

  pure function magnetic_given(step) result(field)
    integer(i32), intent(in) :: step
    real(dp) :: field(3)
    field = [0.0_dp, -2.0e-6_dp, 0.0_dp]*real(step, dp)
  end function magnetic_given

  !> 同じ計算を 1 batch ずつ、受け手が与えるはずの場を設定に足して行う。
  subroutine run_with_configured_fields(coupled, mpi, factor, charge)
    type(app_config), intent(in) :: coupled
    type(mpi_context), intent(inout) :: mpi
    real(dp), intent(in) :: factor
    real(dp), intent(out) :: charge(nelem)
    type(app_config) :: step_app
    type(mesh_type) :: step_mesh
    type(sim_stats) :: before, after
    integer(i32) :: batch

    step_app = coupled
    call build_mesh_from_config(step_app, step_mesh)
    call seed_particles_from_config(step_app, mpi=mpi)
    before = sim_stats()
    do batch = 1_i32, batches
      step_app%sim%batch_count = batch
      step_app%sim%e0 = coupled%sim%e0 + factor*electric_given(batch/2_i32*2_i32)
      step_app%sim%b0 = coupled%sim%b0 + factor*magnetic_given(batch)
      call run_absorption_insulator(step_mesh, step_app, after, initial_stats=before, mpi=mpi)
      before = after
    end do
    charge = 0.0_dp
    if (mpi_is_root(mpi)) charge = step_mesh%q_elem
  end subroutine run_with_configured_fields

  !> 受け手。すべての送信が終わるまで受け取る。
  subroutine receive_frames(plan_table, got)
    type(ctca_export), intent(inout) :: plan_table
    type(frames_type), intent(inout) :: got
    type(ctca_context) :: viewer
    type(ctca_message) :: message
    logical :: has_message
    real(c_double), allocatable :: rows(:, :), values(:)
    integer :: i

    call viewer%open('viewer', plan=plan_table%plan())
    call plan_table%release()
    do
      call viewer%receive('*', message, has_message)
      if (.not. has_message) exit
      select case (trim(message%port()))
      case ('surface')
        call message%copy_to(rows)
        if (size(rows, 1) /= nelem .or. size(rows, 2) /= size(surface_columns)) error stop 'wrong shape of surface'
        do i = 1, nelem
          got%charge(nint(rows(i, 1))) = rows(i, 16)
        end do
        if (message%step() == 0_c_int64_t) got%first_charge = got%charge
        got%surface_count = got%surface_count + 1_i32
      case ('charged')
        call message%copy_to(rows)
        got%selected_rows = size(rows, 1, kind=i32)
      case ('total')
        call message%copy_to(values)
        got%total(message%step()) = values(1)
        got%total_count = got%total_count + 1_i32
      case ('push')
        if (message%kind() /= COTOCOA_INPUT) error stop 'push must be asked for'
        got%electric_steps(got%electric_count) = int(message%step(), i32)
        got%electric_count = got%electric_count + 1_i32
        got%times_agree = got%times_agree .and. &
                          abs(message%time() - real(message%step(), dp)*batch_duration) < 1.0e-9_dp*batch_duration
        call message%reply(electric_given(int(message%step(), i32)))
      case ('turn')
        got%magnetic_steps(got%magnetic_count) = int(message%step(), i32)
        got%seen_steps(got%magnetic_count) = got%total_count - 1_i32
        got%magnetic_count = got%magnetic_count + 1_i32
        got%times_agree = got%times_agree .and. &
                          abs(message%time() - real(message%step(), dp)*batch_duration) < 1.0e-9_dp*batch_duration
        call message%reply(magnetic_given(int(message%step(), i32)))
      case ('density')
        call message%copy_to(values)
        got%charge_density = values
      case ('lowest')
        call message%copy_to(values)
        got%lowest_potential = values(1)
      end select
      call message%complete()
    end do
    call viewer%close()
  end subroutine receive_frames

  !> 電子を平板へ落とす小さい計算と、受け手への接続。
  subroutine write_config()
    integer :: unit

    open (newunit=unit, file=config_path, status='replace', action='write')
    write (unit, '(a)') &
      '[run]', 'batch_count = 5', 'rng_seed = 7', '[run.batch]', 'duration_s = 2.0e-6', &
      '[domain]', 'box_min = [0.0, 0.0, 0.0]', 'box_max = [1.0, 1.0, 1.0]', &
      '[[mesh.parts]]', 'kind = "plane"', 'size_x = 0.9', 'size_y = 0.9', 'nx = 3', 'ny = 3', &
      'surface_side = "normal_plus"', 'center = [0.5, 0.5, 0.2]', &
      '[particles.tracking]', 'dt_s = 1.0e-8', 'max_steps_per_particle = 200', &
      '[[particles.species]]', 'charge_c = -1.602176634e-19', 'mass_kg = 9.10938356e-31', &
      '[particles.species.source]', 'mode = "volume_seed"', &
      'pos_low = [0.1, 0.1, 0.5]', 'pos_high = [0.6, 0.6, 0.6]', &
      '[particles.species.sampling]', 'weight = 100.0', 'volume_macro_particles_per_batch = 6', &
      '[particles.species.distribution]', 'drift_velocity_m_s = [0.0, 0.0, -1.0e6]', 'temperature_k = 0.0', &
      '[fields.solver]', 'method = "direct"', &
      '[fields.external]', 'electric_v_m = [0.0, 0.4, 0.0]', 'magnetic_t = [1.0e-7, 0.0, 0.0]', &
      '[output]', 'enabled = false', &
      '[export]', 'timeout_seconds = 60', '[export.programs.viewer]', &
      '[[export.connections]]', 'from = "surface"', 'to = "viewer.surface"', 'every = 2', &
      '[[export.connections]]', 'from = "surface"', 'to = "viewer.charged"', &
      'columns = ["id", "charge"]', 'selection = "charge < 0"', &
      '[[export.connections]]', 'from = "charge"', 'to = "viewer.total"', 'reduce = "sum"', &
      '[[export.connections]]', 'from = "beach.charge_density"', 'to = "viewer.density"', 'start = 5', &
      '[[export.connections]]', 'from = "potential"', 'to = "viewer.lowest"', 'reduce = "min"', 'start = 5', &
      '[[export.inputs]]', 'from = "viewer.push"', 'to = "e0"', 'every = 2', &
      '[[export.inputs]]', 'from = "viewer.turn"', 'to = "beach.b0"'
    close (unit)
  end subroutine write_config

#else
  implicit none
  print '(a)', 'test_data_export_mpi: skipped, this build has no MPI'
#endif
end program test_data_export_mpi
