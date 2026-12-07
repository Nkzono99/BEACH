!> periodic2 の有限画像殻の面平均を、無限面電荷の平均場から差し引いた滑らかな残り。
!!
!! 有限画像殻（中心セルと周囲 N 層の画像）の電位をセル `C` 上で面平均すると、無限面電荷の平均場
!! `k0(h) = -2*pi*|h|/A` と、滑らかな残り `s(h)` の和になる。`s` は 1/r を画像ブロック
!! `[c-(N+1/2)L, c+(N+1/2)L]^2` 上で積分した閉じた式から `k0` を引いたもので、`h=0` でも解析的である。
!! cached_kneq0 の遠方補正は面平均 0 の残差だけを当てはめ、`s` は実行時に高さの表から引く。
!! 単位は FMM core と同じ raw（1/r、Coulomb 定数なし）。
module bem_periodic_shell_mean
  use bem_kinds, only: dp, i32
  implicit none
  private

  real(dp), parameter :: pi = acos(-1.0_dp)
  ! Dunavant の 5 次の三角形積分則（重心座標の 1 成分目、重み）。
  real(dp), parameter :: dunavant_a(7) = [ &
                         1.0_dp/3.0_dp, 0.059715871789770_dp, 0.470142064105115_dp, 0.470142064105115_dp, &
                         0.797426985353087_dp, 0.101286507323456_dp, 0.101286507323456_dp]
  real(dp), parameter :: dunavant_b(7) = [ &
                         1.0_dp/3.0_dp, 0.470142064105115_dp, 0.059715871789770_dp, 0.470142064105115_dp, &
                         0.101286507323456_dp, 0.797426985353087_dp, 0.101286507323456_dp]
  real(dp), parameter :: dunavant_w(7) = [ &
                         0.225_dp, 0.132394152788506_dp, 0.132394152788506_dp, 0.132394152788506_dp, &
                         0.125939180544827_dp, 0.125939180544827_dp, 0.125939180544827_dp]

  !> 線源ごとの `s` の高さ表。高さの格子は等間隔。
  type, public :: periodic_shell_mean_plan_type
    logical :: ready = .false.
    integer(i32) :: nz = 0_i32
    integer(i32) :: periodic_axes(2) = 0_i32
    integer(i32) :: free_axis = 0_i32
    real(dp) :: z0 = 0.0_dp
    real(dp) :: dz = 0.0_dp
    real(dp) :: inv_dz = 0.0_dp
    !> 平均をとるセルの下端と周期長、画像の層数、softening の二乗。
    real(dp) :: cell_lo(2) = 0.0_dp
    real(dp) :: cell_len(2) = 0.0_dp
    integer(i32) :: image_layers = 0_i32
    real(dp) :: soft2 = 0.0_dp
    !> `(nsrc, nz)`。値と高さ微分。格子点ごとの列が連続するので、refresh は格子点を並列に回して線源の順に足せる。
    real(dp), allocatable :: value(:, :)
    real(dp), allocatable :: slope(:, :)
  end type periodic_shell_mean_plan_type

  !> 電荷を重ねた `S(z) = sum_i q_i s_i(z)` と `dS/dz` の格子値と区間多項式係数。
  type, public :: periodic_shell_mean_state_type
    real(dp), allocatable :: value(:)
    real(dp), allocatable :: slope(:)
    real(dp), allocatable :: poly_c0(:), poly_c1(:), poly_c2(:), poly_c3(:)
    real(dp), allocatable :: slope_c0(:), slope_c1(:), slope_c2(:)
  end type periodic_shell_mean_state_type

  public :: periodic_shell_mean_excess
  public :: periodic_shell_mean_point_excess
  public :: build_periodic_shell_mean_plan
  public :: refresh_periodic_shell_mean_state
  public :: eval_periodic_shell_mean
  public :: eval_periodic_shell_mean_slope
  public :: eval_periodic_shell_mean_value
  public :: reset_periodic_shell_mean_plan
  public :: reset_periodic_shell_mean_state

contains

  !> 単位電荷 1 個の `s(h)` と `ds/dh`（4 隅の平方根を log と atan で共有）。
  pure subroutine periodic_shell_mean_excess(h, x1, x2, y1, y2, area, soft2, s, dsdh)
    real(dp), intent(in) :: h, x1, x2, y1, y2, area, soft2
    real(dp), intent(out) :: s, dsdh
    real(dp) :: h_eff, h2, x1_2, x2_2, y1_2, y2_2, inv_area
    real(dp) :: r22, r12, r21, r11, log_part, atan_part, smooth

    h2 = h*h + soft2
    h_eff = sqrt(h2)
    x1_2 = x1*x1; x2_2 = x2*x2
    y1_2 = y1*y1; y2_2 = y2*y2
    inv_area = 1.0_dp/area
    r22 = sqrt(x2_2 + y2_2 + h2)
    r12 = sqrt(x1_2 + y2_2 + h2)
    r21 = sqrt(x2_2 + y1_2 + h2)
    r11 = sqrt(x1_2 + y1_2 + h2)
    log_part = corner_log_r(x2, y2, x2_2 + h2, y2_2 + h2, r22) - corner_log_r(x1, y2, x1_2 + h2, y2_2 + h2, r12) &
               - corner_log_r(x2, y1, x2_2 + h2, y1_2 + h2, r21) + corner_log_r(x1, y1, x1_2 + h2, y1_2 + h2, r11)
    atan_part = atan(h_eff*r22/abs(x2*y2)) + atan(h_eff*r12/abs(x1*y2)) &
                + atan(h_eff*r21/abs(x2*y1)) + atan(h_eff*r11/abs(x1*y1))
    smooth = (log_part + h_eff*atan_part)*inv_area
    s = smooth + 2.0_dp*pi*(abs(h) - h_eff)*inv_area
    if (h_eff > 0.0_dp) then
      dsdh = ((h/h_eff)*atan_part + 2.0_dp*pi*(sign(1.0_dp, h) - h/h_eff))*inv_area
    else
      dsdh = 0.0_dp
    end if
  end subroutine periodic_shell_mean_excess

  !> 点線源 1 個の `s` と `ds/dh`。平均をとるセルと画像の層数は plan の値を使う。
  pure subroutine periodic_shell_mean_point_excess(plan, source, target_z, s, dsdh)
    type(periodic_shell_mean_plan_type), intent(in) :: plan
    real(dp), intent(in) :: source(3), target_z
    real(dp), intent(out) :: s, dsdh
    real(dp) :: lo(2), hi(2), xs, ys

    lo = plan%cell_lo - real(plan%image_layers, dp)*plan%cell_len
    hi = plan%cell_lo + real(plan%image_layers + 1_i32, dp)*plan%cell_len
    xs = source(plan%periodic_axes(1))
    ys = source(plan%periodic_axes(2))
    call periodic_shell_mean_excess( &
      target_z - source(plan%free_axis), lo(1) - xs, hi(1) - xs, lo(2) - ys, hi(2) - ys, &
      plan%cell_len(1)*plan%cell_len(2), plan%soft2, s, dsdh &
      )
  end subroutine periodic_shell_mean_point_excess

  !> 線源ごとの `s` を高さの格子に表として持つ。
  !! @param[in] periodic_axes 周期軸、free_axis 非周期軸。
  !! @param[in] cell_center 平均をとるセルの周期軸方向の中心。線源から画像ブロックの端まで約 L 離すため線源の中心に置く。
  !! @param[in] cell_len 周期長、image_layers 画像の層数、softening P0 panel では 0。
  !! @param[in] z_min,z_max 評価点がとる高さの範囲、spacing 格子間隔の上限。
  !! @param[in] vertices `(3,3,nsrc)` 三角形の頂点。panel でなければ 3 頂点とも同じ点を渡す。
  subroutine build_periodic_shell_mean_plan( &
    periodic_axes, free_axis, cell_center, cell_len, image_layers, softening, z_min, z_max, spacing, vertices, plan &
    )
    integer(i32), intent(in) :: periodic_axes(2), free_axis, image_layers
    real(dp), intent(in) :: cell_center(2), cell_len(2), softening, z_min, z_max, spacing
    real(dp), intent(in) :: vertices(:, :, :)
    type(periodic_shell_mean_plan_type), intent(inout) :: plan
    integer(i32) :: nsrc, k, i, q, nq, ax1, ax2, fa
    real(dp) :: point(3), weight, z, lo(2), hi(2), area, inv_area, soft2, min_len, p_rad_thresh2, c(3), d1(3), d2(3), d3(3)
    real(dp) :: x1, x2, y1, y2, x1_2, x2_2, y1_2, y2_2, inv_22, inv_12, inv_21, inv_11
    real(dp) :: h, h2, h_eff, r22, r12, r21, r11, log_part, atan_part, s, dsdh
    real(dp), allocatable :: val_loc(:), slp_loc(:)
    real(dp), parameter :: i3_a(3) = [2.0_dp/3.0_dp, 1.0_dp/6.0_dp, 1.0_dp/6.0_dp]
    real(dp), parameter :: i3_b(3) = [1.0_dp/6.0_dp, 2.0_dp/3.0_dp, 1.0_dp/6.0_dp]
    real(dp), parameter :: i3_w = 1.0_dp/3.0_dp
    logical :: is_point, zero_soft

    call reset_periodic_shell_mean_plan(plan)
    if (z_max < z_min .or. spacing <= 0.0_dp) error stop 'periodic shell-mean plan has an invalid height range.'
    nsrc = int(size(vertices, 3), i32)
    plan%periodic_axes = periodic_axes
    plan%free_axis = free_axis
    plan%cell_lo = cell_center - 0.5_dp*cell_len
    plan%cell_len = cell_len
    plan%image_layers = image_layers
    plan%soft2 = softening*softening
    plan%nz = max(2_i32, int(ceiling((z_max - z_min)/spacing), i32) + 1_i32)
    plan%z0 = z_min
    plan%dz = max(z_max - z_min, tiny(1.0_dp))/real(plan%nz - 1_i32, dp)
    plan%inv_dz = 1.0_dp/plan%dz
    allocate (plan%value(nsrc, plan%nz), plan%slope(nsrc, plan%nz))
    lo = plan%cell_lo - real(plan%image_layers, dp)*plan%cell_len
    hi = plan%cell_lo + real(plan%image_layers + 1_i32, dp)*plan%cell_len
    area = plan%cell_len(1)*plan%cell_len(2)
    inv_area = 1.0_dp/area
    min_len = min(plan%cell_len(1), plan%cell_len(2))
    p_rad_thresh2 = (0.1_dp*min_len)**2
    soft2 = plan%soft2
    zero_soft = (soft2 == 0.0_dp)
    ax1 = periodic_axes(1)
    ax2 = periodic_axes(2)
    fa = free_axis
    !$omp parallel default(none) &
    !$omp shared(plan, vertices, nsrc, lo, hi, inv_area, soft2, zero_soft, ax1, ax2, fa, p_rad_thresh2) &
    !$omp private(i, k, q, nq, point, weight, z, is_point, c, d1, d2, d3, x1, x2, y1, y2, x1_2, x2_2, y1_2, y2_2) &
    !$omp private(inv_22, inv_12, inv_21, inv_11, h, h2, h_eff, r22, r12, r21, r11, log_part, atan_part, s, dsdh) &
    !$omp private(val_loc, slp_loc)
    allocate (val_loc(plan%nz), slp_loc(plan%nz))
    !$omp do schedule(static)
    do i = 1_i32, nsrc
      val_loc = 0.0_dp
      slp_loc = 0.0_dp
      is_point = all(vertices(:, 2, i) == vertices(:, 1, i)) .and. all(vertices(:, 3, i) == vertices(:, 1, i))
      if (is_point) then
        nq = 1_i32
      else
        c = (vertices(:, 1, i) + vertices(:, 2, i) + vertices(:, 3, i))/3.0_dp
        d1 = vertices(:, 1, i) - c
        d2 = vertices(:, 2, i) - c
        d3 = vertices(:, 3, i) - c
        if (max(sum(d1*d1), sum(d2*d2), sum(d3*d3)) <= p_rad_thresh2) then
          nq = 3_i32
        else
          nq = 7_i32
        end if
      end if
      do q = 1_i32, nq
        if (nq == 1_i32) then
          point = vertices(:, 1, i)
          weight = 1.0_dp
        else if (nq == 3_i32) then
          point = i3_a(q)*vertices(:, 1, i) + i3_b(q)*vertices(:, 2, i) + &
                  (1.0_dp - i3_a(q) - i3_b(q))*vertices(:, 3, i)
          weight = i3_w
        else
          point = dunavant_a(q)*vertices(:, 1, i) + dunavant_b(q)*vertices(:, 2, i) + &
                  (1.0_dp - dunavant_a(q) - dunavant_b(q))*vertices(:, 3, i)
          weight = dunavant_w(q)
        end if
        x1 = lo(1) - point(ax1); x2 = hi(1) - point(ax1)
        y1 = lo(2) - point(ax2); y2 = hi(2) - point(ax2)
        x1_2 = x1*x1; x2_2 = x2*x2
        y1_2 = y1*y1; y2_2 = y2*y2
        inv_22 = 1.0_dp/abs(x2*y2); inv_12 = 1.0_dp/abs(x1*y2)
        inv_21 = 1.0_dp/abs(x2*y1); inv_11 = 1.0_dp/abs(x1*y1)
        do k = 1_i32, plan%nz
          z = plan%z0 + real(k - 1_i32, dp)*plan%dz
          h = z - point(fa)
          if (zero_soft) then
            h2 = h*h
            h_eff = abs(h)
          else
            h2 = h*h + soft2
            h_eff = sqrt(h2)
          end if
          r22 = sqrt(x2_2 + y2_2 + h2)
          r12 = sqrt(x1_2 + y2_2 + h2)
          r21 = sqrt(x2_2 + y1_2 + h2)
          r11 = sqrt(x1_2 + y1_2 + h2)
          log_part = corner_log_r(x2, y2, x2_2 + h2, y2_2 + h2, r22) - corner_log_r(x1, y2, x1_2 + h2, y2_2 + h2, r12) &
                     - corner_log_r(x2, y1, x2_2 + h2, y1_2 + h2, r21) + corner_log_r(x1, y1, x1_2 + h2, y1_2 + h2, r11)
          atan_part = atan(h_eff*r22*inv_22) + atan(h_eff*r12*inv_12) &
                      + atan(h_eff*r21*inv_21) + atan(h_eff*r11*inv_11)
          if (zero_soft) then
            s = (log_part + h_eff*atan_part)*inv_area
            if (h_eff > 0.0_dp) then
              dsdh = sign(1.0_dp, h)*atan_part*inv_area
            else
              dsdh = 0.0_dp
            end if
          else
            s = (log_part + h_eff*atan_part + 2.0_dp*pi*(abs(h) - h_eff))*inv_area
            if (h_eff > 0.0_dp) then
              dsdh = ((h/h_eff)*atan_part + 2.0_dp*pi*(sign(1.0_dp, h) - h/h_eff))*inv_area
            else
              dsdh = 0.0_dp
            end if
          end if
          val_loc(k) = val_loc(k) + weight*s
          slp_loc(k) = slp_loc(k) + weight*dsdh
        end do
      end do
      plan%value(i, :) = val_loc
      plan%slope(i, :) = slp_loc
    end do
    !$omp end do
    deallocate (val_loc, slp_loc)
    !$omp end parallel
    plan%ready = .true.
  end subroutine build_periodic_shell_mean_plan

  !> 線源電荷から `S` と `dS/dz` の格子値と区間 Hermite 多項式係数を作る。
  subroutine refresh_periodic_shell_mean_state(plan, charge, state)
    type(periodic_shell_mean_plan_type), intent(in) :: plan
    real(dp), intent(in) :: charge(:)
    type(periodic_shell_mean_state_type), intent(inout) :: state
    integer(i32) :: k, nseg
    real(dp) :: v0, v1, m0, m1, dv, hm0, hm1

    if (.not. plan%ready) return
    if (size(charge) /= size(plan%value, 1)) error stop 'periodic shell-mean charge size mismatch.'
    nseg = max(1_i32, plan%nz - 1_i32)
    if (allocated(state%value)) then
      if (size(state%value) /= plan%nz) call reset_periodic_shell_mean_state(state)
    end if
    if (.not. allocated(state%value)) then
      allocate (state%value(plan%nz), state%slope(plan%nz))
      allocate (state%poly_c0(nseg), state%poly_c1(nseg), state%poly_c2(nseg), state%poly_c3(nseg))
      allocate (state%slope_c0(nseg), state%slope_c1(nseg), state%slope_c2(nseg))
    end if
    ! 格子点どうしは独立で、各格子点は線源の順に足す。thread 数によらず同じ値になる。
    !$omp parallel do default(none) schedule(static) shared(plan, charge, state) private(k)
    do k = 1_i32, plan%nz
      state%value(k) = dot_product(plan%value(:, k), charge)
      state%slope(k) = dot_product(plan%slope(:, k), charge)
    end do
    !$omp end parallel do
    do k = 1_i32, plan%nz - 1_i32
      v0 = state%value(k)
      v1 = state%value(k + 1_i32)
      m0 = state%slope(k)
      m1 = state%slope(k + 1_i32)
      dv = v1 - v0
      hm0 = plan%dz*m0
      hm1 = plan%dz*m1
      state%poly_c0(k) = v0
      state%poly_c1(k) = hm0
      state%poly_c2(k) = 3.0_dp*dv - 2.0_dp*hm0 - hm1
      state%poly_c3(k) = -2.0_dp*dv + hm0 + hm1
      state%slope_c0(k) = m0
      state%slope_c1(k) = 6.0_dp*dv*plan%inv_dz - 4.0_dp*m0 - 2.0_dp*m1
      state%slope_c2(k) = -6.0_dp*dv*plan%inv_dz + 3.0_dp*(m0 + m1)
    end do
  end subroutine refresh_periodic_shell_mean_state

  !> 3 次 Hermite 補間した `S(z)` と、同じ多項式の微分 `dS/dz`。電場は電位の勾配と一致する。
  pure subroutine eval_periodic_shell_mean(plan, state, z, value, slope)
    type(periodic_shell_mean_plan_type), intent(in) :: plan
    type(periodic_shell_mean_state_type), intent(in) :: state
    real(dp), intent(in) :: z
    real(dp), intent(out) :: value, slope
    integer(i32) :: k
    real(dp) :: t

    value = 0.0_dp
    slope = 0.0_dp
    if (.not. plan%ready .or. .not. allocated(state%poly_c0)) return
    t = (z - plan%z0)*plan%inv_dz
    k = min(max(int(floor(t), i32), 0_i32), plan%nz - 2_i32)
    t = min(max(t - real(k, dp), 0.0_dp), 1.0_dp)
    k = k + 1_i32
    value = state%poly_c0(k) + t*(state%poly_c1(k) + t*(state%poly_c2(k) + t*state%poly_c3(k)))
    slope = state%slope_c0(k) + t*(state%slope_c1(k) + t*state%slope_c2(k))
  end subroutine eval_periodic_shell_mean

  !> Field-only 3次 Hermite 補間微分 dS/dz（2 FMA）。
  pure subroutine eval_periodic_shell_mean_slope(plan, state, z, slope)
    type(periodic_shell_mean_plan_type), intent(in) :: plan
    type(periodic_shell_mean_state_type), intent(in) :: state
    real(dp), intent(in) :: z
    real(dp), intent(out) :: slope
    integer(i32) :: k
    real(dp) :: t

    slope = 0.0_dp
    if (.not. plan%ready .or. .not. allocated(state%slope_c0)) return
    t = (z - plan%z0)*plan%inv_dz
    k = min(max(int(floor(t), i32), 0_i32), plan%nz - 2_i32)
    t = min(max(t - real(k, dp), 0.0_dp), 1.0_dp)
    k = k + 1_i32
    slope = state%slope_c0(k) + t*(state%slope_c1(k) + t*state%slope_c2(k))
  end subroutine eval_periodic_shell_mean_slope

  !> Potential-only 3次 Hermite 補間値 S(z)（3 FMA）。
  pure subroutine eval_periodic_shell_mean_value(plan, state, z, value)
    type(periodic_shell_mean_plan_type), intent(in) :: plan
    type(periodic_shell_mean_state_type), intent(in) :: state
    real(dp), intent(in) :: z
    real(dp), intent(out) :: value
    integer(i32) :: k
    real(dp) :: t

    value = 0.0_dp
    if (.not. plan%ready .or. .not. allocated(state%poly_c0)) return
    t = (z - plan%z0)*plan%inv_dz
    k = min(max(int(floor(t), i32), 0_i32), plan%nz - 2_i32)
    t = min(max(t - real(k, dp), 0.0_dp), 1.0_dp)
    k = k + 1_i32
    value = state%poly_c0(k) + t*(state%poly_c1(k) + t*(state%poly_c2(k) + t*state%poly_c3(k)))
  end subroutine eval_periodic_shell_mean_value

  subroutine reset_periodic_shell_mean_plan(plan)
    type(periodic_shell_mean_plan_type), intent(inout) :: plan

    if (allocated(plan%value)) deallocate (plan%value)
    if (allocated(plan%slope)) deallocate (plan%slope)
    plan%ready = .false.
    plan%nz = 0_i32
    plan%z0 = 0.0_dp
    plan%dz = 0.0_dp
    plan%inv_dz = 0.0_dp
  end subroutine reset_periodic_shell_mean_plan

  subroutine reset_periodic_shell_mean_state(state)
    type(periodic_shell_mean_state_type), intent(inout) :: state

    if (allocated(state%value)) deallocate (state%value)
    if (allocated(state%slope)) deallocate (state%slope)
    if (allocated(state%poly_c0)) deallocate (state%poly_c0)
    if (allocated(state%poly_c1)) deallocate (state%poly_c1)
    if (allocated(state%poly_c2)) deallocate (state%poly_c2)
    if (allocated(state%poly_c3)) deallocate (state%poly_c3)
    if (allocated(state%slope_c0)) deallocate (state%slope_c0)
    if (allocated(state%slope_c1)) deallocate (state%slope_c1)
    if (allocated(state%slope_c2)) deallocate (state%slope_c2)
  end subroutine reset_periodic_shell_mean_state

  !> 四隅の対数項 x*log(y+r) + y*log(x+r)（r は呼び出し元から共有）。
  pure real(dp) function corner_log_r(x, y, x2_h2, y2_h2, r) result(value)
    real(dp), intent(in) :: x, y, x2_h2, y2_h2, r

    value = x*log_a_plus_r(y, r, x2_h2) + y*log_a_plus_r(x, r, y2_h2)
  end function corner_log_r

  pure real(dp) function log_a_plus_r(a, r, rest) result(value)
    real(dp), intent(in) :: a, r, rest

    if (a >= 0.0_dp) then
      value = log(a + r)
    else
      value = log(rest/(r - a))
    end if
  end function log_a_plus_r

end module bem_periodic_shell_mean
