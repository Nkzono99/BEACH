!> 上部真空領域で周期 k/=0 panel Fourier 和をsource/target因子へ分離する。
module bem_coulomb_fmm_periodic_nonzero_upper_vacuum
  use bem_kinds, only: dp, i32
  use bem_finite, only: is_finite, all_finite
  use bem_constants, only: eps0, pi
  use bem_types, only: mesh_type
  use bem_panel_geometry, only: panel_geometry_type, init_panel_geometry
  use bem_triangle_quadrature, only: fill_panel_quadrature
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private

  integer(i32), parameter, public :: upper_vacuum_eval_ok = 0_i32
  integer(i32), parameter, public :: upper_vacuum_target_not_above_source = 1_i32

  type, public :: periodic_nonzero_upper_vacuum_plan_type
    integer(i32) :: mode_layers = 0_i32
    integer(i32) :: nmode = 0_i32
    integer(i32) :: nelem = 0_i32
    real(dp) :: length_x = 0.0_dp
    real(dp) :: length_y = 0.0_dp
    real(dp) :: source_z_max = 0.0_dp
    real(dp) :: inv_eps0_area = 0.0_dp
    real(dp) :: two_pi_inv_lx = 0.0_dp
    real(dp) :: two_pi_inv_ly = 0.0_dp
    integer(i32), allocatable :: mode_nx(:)
    integer(i32), allocatable :: mode_ny(:)
    real(dp), allocatable :: kx(:)
    real(dp), allocatable :: ky(:)
    real(dp), allocatable :: wave_number(:)
    real(dp), allocatable :: inv_wave_number(:)
    real(dp), allocatable :: kx_over_k(:)
    real(dp), allocatable :: ky_over_k(:)
    real(dp), allocatable :: panel_moment_real(:, :)
    real(dp), allocatable :: panel_moment_imag(:, :)
    !> Source sums for the last refreshed charges; evaluation with use_cache skips the panel loop.
    logical :: cached = .false.
    real(dp), allocatable :: source_real(:)
    real(dp), allocatable :: source_imag(:)
  contains
    procedure :: build => build_periodic_nonzero_upper_vacuum_plan
    procedure :: refresh => refresh_periodic_nonzero_upper_vacuum
  end type periodic_nonzero_upper_vacuum_plan_type

  ! Plain procedure, not a binding: see the note on the point evaluations of bem_electrostatic_snapshot.
  public :: eval_periodic_nonzero_upper_vacuum

contains

  subroutine build_periodic_nonzero_upper_vacuum_plan(self, mesh, length_x, length_y, mode_layers)
    class(periodic_nonzero_upper_vacuum_plan_type), intent(out) :: self
    type(mesh_type), intent(in) :: mesh
    real(dp), intent(in) :: length_x, length_y
    integer(i32), intent(in) :: mode_layers
    real(dp) :: source_phase, source_decay, normalized_weight, tmp_r, acc_re, acc_im
    integer(i32) :: element, mode, nx, ny, point, status, i, j, tmp_i
    type(panel_geometry_type) :: panel
    real(dp), allocatable :: quad_position(:, :, :), quad_weight(:, :)

    if (mesh%nelem < 1_i32) error stop 'upper-vacuum Fourier plan requires a non-empty mesh.'
    if (.not. ieee_is_finite(length_x) .or. .not. ieee_is_finite(length_y) .or. &
        length_x <= 0.0_dp .or. length_y <= 0.0_dp) then
      error stop 'upper-vacuum Fourier plan requires finite positive periods.'
    end if
    if (mode_layers < 1_i32) error stop 'upper-vacuum Fourier plan requires positive mode layers.'
    if (any(mesh%panel_area <= 0.0_dp)) then
      error stop 'upper-vacuum Fourier plan requires non-degenerate panels.'
    end if

    self%mode_layers = mode_layers
    ! Hermitian half-space: (nx > 0, all ny) and (nx == 0, ny > 0) = half of all nonzero modes.
    self%nmode = ((2_i32*mode_layers + 1_i32)**2 - 1_i32)/2_i32
    self%nelem = mesh%nelem
    self%length_x = length_x
    self%length_y = length_y
    self%source_z_max = maxval(mesh%bb_max(3, :))
    self%inv_eps0_area = 1.0_dp/(eps0*length_x*length_y)
    self%two_pi_inv_lx = 2.0_dp*pi/length_x
    self%two_pi_inv_ly = 2.0_dp*pi/length_y
    allocate (self%mode_nx(self%nmode), self%mode_ny(self%nmode))
    allocate (self%kx(self%nmode), self%ky(self%nmode), self%wave_number(self%nmode))
    allocate (self%inv_wave_number(self%nmode), self%kx_over_k(self%nmode), self%ky_over_k(self%nmode))
    allocate (self%panel_moment_real(self%nelem, self%nmode))
    allocate (self%panel_moment_imag(self%nelem, self%nmode))

    mode = 0_i32
    do nx = 0_i32, mode_layers
      do ny = -mode_layers, mode_layers
        if (nx == 0_i32 .and. ny <= 0_i32) cycle
        mode = mode + 1_i32
        self%mode_nx(mode) = nx
        self%mode_ny(mode) = ny
        self%kx(mode) = self%two_pi_inv_lx*real(nx, dp)
        self%ky(mode) = self%two_pi_inv_ly*real(ny, dp)
        self%wave_number(mode) = sqrt(self%kx(mode)**2 + self%ky(mode)**2)
      end do
    end do

    ! Sort modes in ascending wave_number order for early exponential cutoff during eval.
    do i = 2_i32, self%nmode
      tmp_r = self%wave_number(i)
      tmp_i = self%mode_nx(i)
      ny = self%mode_ny(i)
      j = i - 1_i32
      do while (j >= 1_i32)
        if (self%wave_number(j) <= tmp_r) exit
        self%wave_number(j + 1_i32) = self%wave_number(j)
        self%mode_nx(j + 1_i32) = self%mode_nx(j)
        self%mode_ny(j + 1_i32) = self%mode_ny(j)
        j = j - 1_i32
      end do
      self%wave_number(j + 1_i32) = tmp_r
      self%mode_nx(j + 1_i32) = tmp_i
      self%mode_ny(j + 1_i32) = ny
    end do
    do mode = 1_i32, self%nmode
      self%kx(mode) = self%two_pi_inv_lx*real(self%mode_nx(mode), dp)
      self%ky(mode) = self%two_pi_inv_ly*real(self%mode_ny(mode), dp)
      self%inv_wave_number(mode) = 1.0_dp/self%wave_number(mode)
      self%kx_over_k(mode) = self%kx(mode)*self%inv_wave_number(mode)
      self%ky_over_k(mode) = self%ky(mode)*self%inv_wave_number(mode)
    end do

    ! 面積が正の panel だけなので、各 panel の 7 点 cubature を作れる。
    allocate (quad_position(3, 7, self%nelem), quad_weight(7, self%nelem))
    !$omp parallel do default(none) schedule(static) shared(self, mesh, quad_position, quad_weight) private(element, panel, status)
    do element = 1, self%nelem
      call init_panel_geometry(mesh%v0(:, element), mesh%v1(:, element), mesh%v2(:, element), panel, status)
      call fill_panel_quadrature(panel, quad_position(:, :, element), quad_weight(:, element))
      quad_weight(:, element) = quad_weight(:, element)/mesh%panel_area(element)
    end do
    !$omp end parallel do

    !$omp parallel do default(none) schedule(static) shared(self, quad_position, quad_weight) &
    !$omp private(mode, element, point, normalized_weight, source_phase, source_decay, acc_re, acc_im)
    do mode = 1_i32, self%nmode
      do element = 1_i32, self%nelem
        acc_re = 0.0_dp
        acc_im = 0.0_dp
        do point = 1_i32, 7_i32
          normalized_weight = quad_weight(point, element)
          source_phase = self%kx(mode)*quad_position(1, point, element) + &
                         self%ky(mode)*quad_position(2, point, element)
          source_decay = exp(self%wave_number(mode)*(quad_position(3, point, element) - self%source_z_max))
          acc_re = acc_re + normalized_weight*source_decay*cos(source_phase)
          acc_im = acc_im - normalized_weight*source_decay*sin(source_phase)
        end do
        self%panel_moment_real(element, mode) = acc_re
        self%panel_moment_imag(element, mode) = acc_im
      end do
    end do
    !$omp end parallel do
  end subroutine build_periodic_nonzero_upper_vacuum_plan

  !> Store the per-mode source sums of the given charges so that eval(use_cache=.true.) costs O(nmode).
  subroutine refresh_periodic_nonzero_upper_vacuum(self, charge)
    class(periodic_nonzero_upper_vacuum_plan_type), intent(inout) :: self
    real(dp), intent(in) :: charge(:)
    integer(i32) :: mode

    if (self%nmode < 1_i32) error stop 'upper-vacuum Fourier plan must be built before refresh.'
    if (size(charge) /= self%nelem) error stop 'upper-vacuum Fourier charge size mismatch.'
    if (.not. all_finite(charge)) error stop 'upper-vacuum Fourier charges must be finite.'
    if (.not. allocated(self%source_real)) allocate (self%source_real(self%nmode), self%source_imag(self%nmode))
    ! mode ごとの和は互いに独立で、各 mode の中では panel の順に足す。thread 数によらず同じ値になる。
    !$omp parallel do default(none) schedule(static) shared(self, charge) private(mode)
    do mode = 1, self%nmode
      self%source_real(mode) = dot_product(charge, self%panel_moment_real(:, mode))
      self%source_imag(mode) = dot_product(charge, self%panel_moment_imag(:, mode))
    end do
    !$omp end parallel do
    self%cached = .true.
  end subroutine refresh_periodic_nonzero_upper_vacuum

  subroutine eval_periodic_nonzero_upper_vacuum(self, charge, target, potential, field, status, mode_layers, use_cache)
    type(periodic_nonzero_upper_vacuum_plan_type), intent(in) :: self
    real(dp), intent(in) :: charge(:)
    real(dp), intent(in) :: target(3)
    real(dp), intent(out) :: potential, field(3)
    integer(i32), intent(out) :: status
    integer(i32), intent(in), optional :: mode_layers
    logical, intent(in), optional :: use_cache
    real(dp) :: coefficient, cosine_phase, sine_phase, target_decay, dz, arg
    real(dp) :: mode_real, mode_imag, source_real, source_imag
    real(dp) :: c1x, s1x, c1y, s1y, cx_n, sx_n, cy_n, sy_n
    real(dp) :: cx_buf(0:64), sx_buf(0:64), cy_buf(-64:64), sy_buf(-64:64)
    real(dp), allocatable :: cx_dyn(:), sx_dyn(:), cy_dyn(:), sy_dyn(:)
    integer(i32) :: mode, n, max_layer, nx, ny
    logical :: from_cache, filter_layers, use_stack_trig

    from_cache = .false.
    if (present(use_cache)) from_cache = use_cache
    if (.not. all(is_finite(target))) error stop 'upper-vacuum Fourier target must be finite.'
    if (size(charge) /= self%nelem) error stop 'upper-vacuum Fourier charge size mismatch.'
    if (from_cache) then
      if (.not. self%cached) error stop 'upper-vacuum Fourier plan has no refreshed source sums.'
    else
      if (.not. all_finite(charge)) error stop 'upper-vacuum Fourier charges must be finite.'
    end if
    potential = 0.0_dp
    field = 0.0_dp
    dz = target(3) - self%source_z_max
    if (dz <= 0.0_dp) then
      status = upper_vacuum_target_not_above_source
      return
    end if

    filter_layers = present(mode_layers)
    max_layer = self%mode_layers
    if (filter_layers) max_layer = min(max_layer, mode_layers)
    ! Angle-addition recurrence: only 2 cos/sin evaluations per target point, stack-allocated for max_layer <= 64.
    c1x = cos(self%two_pi_inv_lx*target(1))
    s1x = sin(self%two_pi_inv_lx*target(1))
    c1y = cos(self%two_pi_inv_ly*target(2))
    s1y = sin(self%two_pi_inv_ly*target(2))
    use_stack_trig = (max_layer <= 64_i32)
    if (use_stack_trig) then
      cx_buf(0) = 1.0_dp; sx_buf(0) = 0.0_dp
      cy_buf(0) = 1.0_dp; sy_buf(0) = 0.0_dp
      do n = 1_i32, max_layer
        cx_buf(n) = cx_buf(n - 1_i32)*c1x - sx_buf(n - 1_i32)*s1x
        sx_buf(n) = sx_buf(n - 1_i32)*c1x + cx_buf(n - 1_i32)*s1x
        cy_buf(n) = cy_buf(n - 1_i32)*c1y - sy_buf(n - 1_i32)*s1y
        sy_buf(n) = sy_buf(n - 1_i32)*c1y + cy_buf(n - 1_i32)*s1y
        cy_buf(-n) = cy_buf(n)
        sy_buf(-n) = -sy_buf(n)
      end do
    else
      allocate (cx_dyn(0:max_layer), sx_dyn(0:max_layer), cy_dyn(-max_layer:max_layer), sy_dyn(-max_layer:max_layer))
      cx_dyn(0) = 1.0_dp; sx_dyn(0) = 0.0_dp
      cy_dyn(0) = 1.0_dp; sy_dyn(0) = 0.0_dp
      do n = 1_i32, max_layer
        cx_dyn(n) = cx_dyn(n - 1_i32)*c1x - sx_dyn(n - 1_i32)*s1x
        sx_dyn(n) = sx_dyn(n - 1_i32)*c1x + cx_dyn(n - 1_i32)*s1x
        cy_dyn(n) = cy_dyn(n - 1_i32)*c1y - sy_dyn(n - 1_i32)*s1y
        sy_dyn(n) = sy_dyn(n - 1_i32)*c1y + cy_dyn(n - 1_i32)*s1y
        cy_dyn(-n) = cy_dyn(n)
        sy_dyn(-n) = -sy_dyn(n)
      end do
    end if

    ! Factor 2 from Hermitian conjugate pairing turns 1/(2*eps0*A) into 1/(eps0*A).
    coefficient = self%inv_eps0_area
    do mode = 1_i32, self%nmode
      arg = self%wave_number(mode)*dz
      if (arg > 38.0_dp) exit
      nx = self%mode_nx(mode)
      ny = self%mode_ny(mode)
      if (filter_layers) then
        if (nx > max_layer .or. abs(ny) > max_layer) cycle
      end if
      if (from_cache) then
        source_real = self%source_real(mode)
        source_imag = self%source_imag(mode)
      else
        source_real = dot_product(charge, self%panel_moment_real(:, mode))
        source_imag = dot_product(charge, self%panel_moment_imag(:, mode))
      end if
      if (use_stack_trig) then
        cx_n = cx_buf(nx); sx_n = sx_buf(nx)
        cy_n = cy_buf(ny); sy_n = sy_buf(ny)
      else
        cx_n = cx_dyn(nx); sx_n = sx_dyn(nx)
        cy_n = cy_dyn(ny); sy_n = sy_dyn(ny)
      end if
      cosine_phase = cx_n*cy_n - sx_n*sy_n
      sine_phase = sx_n*cy_n + cx_n*sy_n
      target_decay = exp(-arg)
      mode_real = target_decay*(source_real*cosine_phase - source_imag*sine_phase)
      mode_imag = target_decay*(source_real*sine_phase + source_imag*cosine_phase)
      potential = potential + mode_real*self%inv_wave_number(mode)
      field(1) = field(1) + self%kx_over_k(mode)*mode_imag
      field(2) = field(2) + self%ky_over_k(mode)*mode_imag
      field(3) = field(3) + mode_real
    end do
    potential = potential*coefficient
    field = field*coefficient
    status = upper_vacuum_eval_ok
  end subroutine eval_periodic_nonzero_upper_vacuum

end module bem_coulomb_fmm_periodic_nonzero_upper_vacuum
