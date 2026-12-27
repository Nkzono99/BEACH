!> `beach.toml` の `[export]` を読み、送れる量と受け取れる値の一覧と照合する。書式の検査と接続の計画の作成は CoToCoA が行う。
module bem_data_export_config
  use tomlf, only: toml_table
  use cotocoa_toml, only: ctca_export, ctca_status, ctca_export_stop, ctca_read_export
  implicit none
  private

  !> 接続の計画の中での BEACH の名前。
  character(len=*), parameter, public :: export_program = 'beach'
  !> 要素を 1 行とする表の名前と列。列の順は `bem_data_export` が渡す順と同じ。
  character(len=*), parameter, public :: surface_table = 'surface'
  character(len=14), parameter, public :: surface_columns(18) = [character(len=14) :: &
                                                                 'id', 'mesh_id', 'x', 'y', 'z', 'area', &
                                                                 'x1', 'y1', 'z1', 'x2', 'y2', 'z2', 'x3', 'y3', 'z3', &
                                                                 'charge', 'charge_density', 'potential']
  integer, parameter, public :: surface_id_column = 1
  integer, parameter, public :: surface_potential_column = 18
  !> 要素番号を軸にした 1 次元の格子。表では使えない `reduce` と `trigger` のために、同じ値をこの形でも渡す。
  character(len=*), parameter, public :: element_axis = 'element'
  character(len=14), parameter, public :: element_quantities(3) = [character(len=14) :: &
                                                                   'charge', 'charge_density', 'potential']
  character(len=5), parameter, public :: element_units(3) = [character(len=5) :: 'C', 'C/m^2', 'V']
  !> 他のプログラムから受け取れる一様な電場と磁場。設定の `fields.external` に足す。
  character(len=*), parameter, public :: electric_input = 'e0', magnetic_input = 'b0'

  public :: ctca_export
  public :: read_export_table

contains

  !> `[export]` を document から取り出して読む。無ければ `table%given()` は偽。誤りがあれば理由を表示して停止する。
  !! @param[inout] document 読み込んだ TOML 文書。
  !! @param[inout] table 読み取った接続の計画。
  !! @param[out] takes_magnetic `[[export.inputs]]` が一様磁場を与えるか。
  subroutine read_export_table(document, table, takes_magnetic)
    type(toml_table), intent(inout) :: document
    type(ctca_export), intent(inout) :: table
    logical, intent(out) :: takes_magnetic
    type(ctca_status) :: status
    character(len=*), parameter :: nl = new_line('a')

    call ctca_read_export(document, export_program, export_provides(), table, status)
    if (status%code /= 0) call ctca_export_stop(status)
    takes_magnetic = .false.
    if (table%given()) takes_magnetic = index(table%plan(), nl//'to '//export_program//' '//magnetic_input//nl) > 0
  end subroutine read_export_table

  !> 送れる量と受け取れる値の一覧。1 行に 1 つ、形・名前・軸または列を並べる。
  function export_provides() result(provides)
    character(len=:), allocatable :: provides
    integer :: i

    provides = 'rows '//surface_table
    do i = 1, size(surface_columns)
      provides = provides//' '//trim(surface_columns(i))
    end do
    do i = 1, size(element_quantities)
      provides = provides//new_line('a')//'grid '//trim(element_quantities(i))//' '//element_axis
    end do
    provides = provides//new_line('a')//'input '//electric_input//new_line('a')//'input '//magnetic_input
  end function export_provides

end module bem_data_export_config
