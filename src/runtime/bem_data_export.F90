!> 計算中の表面の状態を、`beach.toml` の `[export]` に従って同じ MPI job の他のプログラムへ渡し、
!! 他のプログラムが計算した一様な電場と磁場を受け取る。範囲や時刻の選択と通信は CoToCoA が行う。接続が無い run では、どの手続きも何もしない。
module bem_data_export
  use, intrinsic :: iso_c_binding, only: c_int64_t
  use bem_kinds, only: dp, i32
  use bem_types, only: mesh_type
  use bem_mpi, only: mpi_context
  use bem_data_export_config, only: ctca_export
#ifdef USE_MPI
  use bem_mpi, only: mpi_get_rank_size, mpi_split_count, mpi_use_communicator
  use bem_data_export_config, only: export_program, surface_table, surface_columns, surface_id_column, &
                                    surface_potential_column, element_axis, element_quantities, element_units, &
                                    electric_input, magnetic_input
  use cotocoa, only: ctca_context, ctca_status, ctca_column_of, ctca_export_launch, ctca_export_stop
#else
  use bem_config_toml, only: stop_config_error
#endif
  implicit none
  private

  public :: launch_export_programs

  type, public :: data_export_type
    private
    logical :: active = .false.
    !> 最後の `wants` の batch と、そこで取り出される量。
    integer(c_int64_t) :: step = -1_c_int64_t
    logical :: table_wanted = .false.
    logical :: quantity_wanted(3) = .false.
    logical :: takes_magnetic = .false.
    !> この rank が受け持つ要素の範囲。受け持ちが無ければ `last_element < first_element`。
    integer(i32), public :: first_element = 1_i32
    integer(i32), public :: last_element = 0_i32
    integer(i32), allocatable :: element_id(:)
    real(dp), allocatable :: charge_density(:)
    !> 要素重心の電位 [V]。`needs_potential` が真の batch で、`send` の前に呼び出し側が受け持ちの要素を埋める。
    real(dp), allocatable, public :: potential(:)
#ifdef USE_MPI
    type(ctca_context) :: context
#endif
  contains
    procedure :: open => open_data_export
    procedure :: define_mesh
    procedure :: define_external_fields
    procedure :: take_external_fields
    procedure :: wants
    procedure :: needs_potential
    procedure :: send
    procedure :: close => close_data_export
  end type data_export_type

contains

  !> `command` のある受け手を起動する。job の最後の rank が受け手になり、そこからは戻らない。
  !! OpenMP の runtime を使うより前、MPI の初期化より前に、全 rank で呼ぶ。
  subroutine launch_export_programs(table)
    type(ctca_export), intent(in) :: table
#ifdef USE_MPI
    type(ctca_status) :: status
#endif

    if (.not. table%given()) return
#ifdef USE_MPI
    call ctca_export_launch(table, status)
    if (status%code /= 0) call ctca_export_stop(status)
#else
    call stop_config_error('[export] needs a BEACH executable built with MPI, such as by make build-mpi.')
#endif
  end subroutine launch_export_programs

  !> 接続を開き、以後の BEACH の通信を、受け手を除いた communicator に移す。job の全 rank の collective。
  !! `[export]` のほか、`cotocoa run` が起動した job でも開く。計画はそのとき環境変数 COTOCOA_PLAN にある。
  subroutine open_data_export(self, table, mpi)
    class(data_export_type), intent(inout) :: self
    type(ctca_export), intent(inout) :: table
    type(mpi_context), intent(inout) :: mpi
#ifdef USE_MPI
    integer :: length, status

    call get_environment_variable('COTOCOA_PLAN', length=length, status=status)
    if (table%given()) then
      call self%context%open(export_program, plan=table%plan())
    else if (status == 0 .and. length > 0) then
      call self%context%open(export_program)
    else
      return
    end if
    call table%release()
    call mpi_use_communicator(mpi, self%context%comm())
    self%active = .true.
#endif
  end subroutine open_data_export

  !> 送れる量を登録する。要素は rank に均等に分け、受け持ちの分だけを送る。メッシュができた後、計算の前に呼ぶ。
  subroutine define_mesh(self, mesh, mpi)
    class(data_export_type), intent(inout) :: self
    type(mesh_type), intent(in) :: mesh
    type(mpi_context), intent(in) :: mpi
#ifdef USE_MPI
    integer(i32) :: rank, ranks, i, count

    if (.not. self%active) return
    call mpi_get_rank_size(rank, ranks, mpi)
    count = mpi_split_count(mesh%nelem, rank, ranks)
    self%first_element = 1_i32
    do i = 0_i32, rank - 1_i32
      self%first_element = self%first_element + mpi_split_count(mesh%nelem, i, ranks)
    end do
    self%last_element = self%first_element + count - 1_i32
    allocate (self%element_id(mesh%nelem), self%charge_density(mesh%nelem), self%potential(mesh%nelem))
    self%element_id = [(i, i=1_i32, mesh%nelem)]
    self%potential = 0.0_dp

    call self%context%define_rows(surface_table, surface_columns, id_column=surface_id_column, time_unit='s')
    do i = 1_i32, size(element_quantities, kind=i32)
      call self%context%define( &
        trim(element_quantities(i)), [int(mesh%nelem, c_int64_t)], [int(self%first_element - 1_i32, c_int64_t)], &
        [int(count, c_int64_t)], &
        axes=[element_axis], units=trim(element_units(i)), time_unit='s' &
        )
    end do
#endif
  end subroutine define_mesh

  !> 受け取れる値を登録する。計算の前に呼ぶ。
  !! @param[in] magnetic 一様磁場を受け取れる設定か。外部シースのモデルは磁場の無いシースを解くので受け取れない。
  subroutine define_external_fields(self, magnetic)
    class(data_export_type), intent(inout) :: self
    logical, intent(in) :: magnetic
#ifdef USE_MPI
    integer(c_int64_t), parameter :: vector(1) = 3_c_int64_t, first(1) = 0_c_int64_t

    if (.not. self%active) return
    self%takes_magnetic = magnetic
    call self%context%define_input(electric_input, vector, first, vector, units='V/m', time_unit='s')
    if (magnetic) call self%context%define_input(magnetic_input, vector, first, vector, units='T', time_unit='s')
#endif
  end subroutine define_external_fields

  !> この batch で使う一様な電場と磁場を受け取る。値が変わらないときと、与えるプログラムが無いときは、引数を変えない。
  !! 与えるプログラムがあれば答えを待つ。全 rank の collective。
  !! @param[in] batch これから計算する batch。
  !! @param[in] simulated_time 計算し終えた時刻 [s]。
  !! @param[in] batch_duration batch の時間幅 [s]。0 なら時刻を伝えない。
  !! @param[inout] electric 受け取った電場 [V/m]。
  !! @param[inout] magnetic 受け取った磁場 [T]。
  subroutine take_external_fields(self, batch, simulated_time, batch_duration, electric, magnetic)
    class(data_export_type), intent(inout) :: self
    integer(i32), intent(in) :: batch
    real(dp), intent(in) :: simulated_time, batch_duration
    real(dp), intent(inout) :: electric(3), magnetic(3)

#ifdef USE_MPI
    if (.not. self%active) return
    call take(electric_input, electric)
    if (self%takes_magnetic) call take(magnetic_input, magnetic)

  contains

    subroutine take(name, values)
      character(len=*), intent(in) :: name
      real(dp), intent(inout) :: values(3)
      logical :: given

      ! 時刻は、送る量と同じく、その batch を終えた時刻で表す。
      if (batch_duration > 0.0_dp) then
        call self%context%input( &
          name, values, given, int(batch, c_int64_t), time=simulated_time + batch_duration, time_step=batch_duration &
          )
      else
        call self%context%input(name, values, given, int(batch, c_int64_t))
      end if
    end subroutine take
#endif
  end subroutine take_external_fields

  !> この batch の状態を取り出す接続があるか。答えは全 rank で同じ。条件付きの接続があると collective になる。
  logical function wants(self, batch)
    class(data_export_type), intent(inout) :: self
    integer(i32), intent(in) :: batch
#ifdef USE_MPI
    integer :: i
#endif

    wants = .false.
    if (.not. self%active) return
#ifdef USE_MPI
    self%step = int(batch, c_int64_t)
    self%table_wanted = self%context%wants(surface_table, self%step)
    do i = 1, size(element_quantities)
      self%quantity_wanted(i) = self%context%wants(trim(element_quantities(i)), self%step)
    end do
    wants = self%table_wanted .or. any(self%quantity_wanted)
#endif
  end function wants

  !> 最後の `wants` の batch で、要素の電位を読む接続があるか。答えは全 rank で同じ。
  logical function needs_potential(self)
    class(data_export_type), intent(in) :: self

    needs_potential = .false.
#ifdef USE_MPI
    needs_potential = self%quantity_wanted(3)
    if (self%table_wanted .and. .not. needs_potential) then
      needs_potential = self%context%rows_needs(surface_table, surface_potential_column)
    end if
#endif
  end function needs_potential

  !> 最後の `wants` の batch の状態を渡す。選ばれた分をコピーして戻る。
  !! @param[in] mesh 全要素の形状と電荷。
  !! @param[in] time 模擬した時刻 [s]。
  subroutine send(self, mesh, time)
    class(data_export_type), intent(inout), target :: self
    type(mesh_type), intent(in), target :: mesh
    real(dp), intent(in) :: time

#ifdef USE_MPI
    self%charge_density = 0.0_dp
    where (mesh%panel_area > 0.0_dp) self%charge_density = mesh%q_elem/mesh%panel_area
    if (self%table_wanted) then
      call self%context%rows_begin( &
        surface_table, self%step, &
        [ctca_column_of(self%element_id), ctca_column_of(mesh%elem_mesh_id), &
         ctca_column_of(mesh%centers(1, :)), ctca_column_of(mesh%centers(2, :)), ctca_column_of(mesh%centers(3, :)), &
         ctca_column_of(mesh%panel_area), &
         ctca_column_of(mesh%v0(1, :)), ctca_column_of(mesh%v0(2, :)), ctca_column_of(mesh%v0(3, :)), &
         ctca_column_of(mesh%v1(1, :)), ctca_column_of(mesh%v1(2, :)), ctca_column_of(mesh%v1(3, :)), &
         ctca_column_of(mesh%v2(1, :)), ctca_column_of(mesh%v2(2, :)), ctca_column_of(mesh%v2(3, :)), &
         ctca_column_of(mesh%q_elem), ctca_column_of(self%charge_density), ctca_column_of(self%potential)] &
        )
      call self%context%rows_scan( &
        surface_table, 0, int(self%first_element, c_int64_t), &
        int(self%last_element - self%first_element + 1_i32, c_int64_t) &
        )
      call self%context%publish_rows(surface_table, self%step, time=time)
    end if
    if (self%quantity_wanted(1)) call self%context%publish('charge', mesh%q_elem, self%step, time=time)
    if (self%quantity_wanted(2)) call self%context%publish('charge_density', self%charge_density, self%step, time=time)
    if (self%quantity_wanted(3)) call self%context%publish('potential', self%potential, self%step, time=time)
#endif
  end subroutine send

  !> 渡したものを受け手が処理し終えるまで待ち、接続を閉じる。`mpi_shutdown` の前に全 rank で呼ぶ。
  subroutine close_data_export(self)
    class(data_export_type), intent(inout) :: self

    if (.not. self%active) return
#ifdef USE_MPI
    call self%context%close()
#endif
    self%active = .false.
  end subroutine close_data_export

end module bem_data_export
