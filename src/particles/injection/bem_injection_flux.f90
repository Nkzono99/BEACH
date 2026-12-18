!> Maxwell reservoirの流束、macro粒子数、面速度sampling。
module bem_injection_flux
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use bem_kinds, only: dp, i32, i64
  use bem_constants, only: k_boltzmann, pi
  use bem_injection_geometry, only: compute_face_area_from_bounds, resolve_face_axes, resolve_face_geometry
  use bem_injection_random, only: sample_standard_normal
  use bem_counter_rng, only: counter_uniforms
  implicit none
  private

  real(dp), parameter :: default_velocity_sigma_cutoff = 6.0_dp
  real(dp), parameter :: inv_sqrt_2 = 7.07106781186547524d-1

  public :: compute_inflow_flux_from_drifting_maxwellian
  public :: compute_inflow_flux_from_kappa
  public :: compute_macro_particles_for_batch
  public :: sample_reservoir_face_particle_counter
  public :: sample_tabulated_face_particle_counter
  public :: sample_flux_weighted_normal_component

contains

  !> drifting Maxwellian の片側流入束 [#/m^2/s] を返す。
  !! @param[in] number_density_m3 粒子数密度 [1/m^3]。
  !! @param[in] temperature_k 温度 [K]。
  !! @param[in] m_particle 粒子1個あたりの質量 [kg]。
  !! @param[in] drift_velocity ドリフト速度ベクトル `(vx,vy,vz)` [m/s]。
  !! @param[in] inward_normal 注入面の内向き単位法線ベクトル。
  !! @param[in] vmin_normal 法線速度の下限 [m/s]（省略時は 0）。
  !! @return gamma_in 片側流入束 [1/m^2/s]。
  pure real(dp) function compute_inflow_flux_from_drifting_maxwellian( &
    number_density_m3, temperature_k, m_particle, drift_velocity, inward_normal, vmin_normal &
    ) result(gamma_in)
    real(dp), intent(in) :: number_density_m3
    real(dp), intent(in) :: temperature_k
    real(dp), intent(in) :: m_particle
    real(dp), intent(in) :: drift_velocity(3)
    real(dp), intent(in) :: inward_normal(3)
    real(dp), intent(in), optional :: vmin_normal
    real(dp) :: sigma, u_n, vmin

    if (number_density_m3 < 0.0_dp) error stop "number density [m^-3] must be >= 0"
    if (temperature_k < 0.0_dp) error stop "temperature [K] must be >= 0"
    if (m_particle <= 0.0_dp) error stop "particle mass [kg] must be > 0"

    vmin = 0.0_dp
    if (present(vmin_normal)) vmin = max(0.0_dp, vmin_normal)
    u_n = dot_product(drift_velocity, inward_normal)
    sigma = sqrt(k_boltzmann*temperature_k/m_particle)
    if (sigma <= 0.0_dp) then
      if (u_n < vmin) then
        gamma_in = 0.0_dp
      else
        gamma_in = number_density_m3*u_n
      end if
      return
    end if

    gamma_in = number_density_m3*flux_weighted_normal_tail(vmin, u_n, sigma)
  end function compute_inflow_flux_from_drifting_maxwellian

  !> 中心 3 次元 kappa 分布（ドリフトなし、運動温度 temperature_k、指数 kappa > 1.5）の片側流入束 [#/m^2/s] を返す。
  pure real(dp) function compute_inflow_flux_from_kappa( &
    number_density_m3, temperature_k, m_particle, kappa, vmin_normal &
    ) result(gamma_in)
    real(dp), intent(in) :: number_density_m3, temperature_k, m_particle, kappa
    real(dp), intent(in), optional :: vmin_normal
    real(dp) :: vmin, s_j, e_cut_j, log_beta

    if (number_density_m3 < 0.0_dp) error stop "number density [m^-3] must be >= 0"
    if (temperature_k <= 0.0_dp) error stop "distribution.kappa temperature [K] must be > 0"
    if (m_particle <= 0.0_dp) error stop "particle mass [kg] must be > 0"
    if (kappa <= 1.5_dp) error stop "distribution.kappa must be > 1.5"

    vmin = 0.0_dp
    if (present(vmin_normal)) vmin = max(0.0_dp, vmin_normal)
    s_j = (kappa - 1.5_dp)*k_boltzmann*temperature_k
    e_cut_j = 0.5_dp*m_particle*vmin*vmin
    log_beta = log_gamma(kappa - 0.5_dp) + log_gamma(0.5_dp) - log_gamma(kappa)
    gamma_in = number_density_m3*sqrt(2.0_dp*s_j/m_particle)/(2.0_dp*(kappa - 1.0_dp)*exp(log_beta))* &
               exp((1.0_dp - kappa)*log(1.0_dp + e_cut_j/s_j))
  end function compute_inflow_flux_from_kappa

  !> 物理流量・重み・残差から今バッチのマクロ粒子数を決める。
  !! @param[in] number_density_m3 粒子数密度 [1/m^3]。
  !! @param[in] temperature_k 温度 [K]。
  !! @param[in] m_particle 粒子1個あたりの質量 [kg]。
  !! @param[in] drift_velocity ドリフト速度ベクトル `(vx,vy,vz)` [m/s]。
  !! @param[in] box_min シミュレーションボックス下限座標 `(x,y,z)` [m]。
  !! @param[in] box_max シミュレーションボックス上限座標 `(x,y,z)` [m]。
  !! @param[in] inject_face 注入面識別子（`x_low/x_high/y_low/y_high/z_low/z_high`）。
  !! @param[in] pos_low 注入口矩形の下限座標 `(x,y,z)` [m]。
  !! @param[in] pos_high 注入口矩形の上限座標 `(x,y,z)` [m]。
  !! @param[in] batch_duration 1バッチの物理時間長 [s]。
  !! @param[in] w_particle マクロ粒子重み。
  !! @param[inout] residual 前バッチから繰り越すマクロ粒子端数（呼び出し後に更新）。
  !! @param[out] n_macro 今バッチで生成するマクロ粒子数。
  !! @param[in] vmin_normal 法線速度の下限 [m/s]（省略時は 0）。
  subroutine compute_macro_particles_for_batch( &
    number_density_m3, temperature_k, m_particle, drift_velocity, box_min, box_max, inject_face, pos_low, pos_high, &
    batch_duration, w_particle, residual, n_macro, vmin_normal, kappa &
    )
    real(dp), intent(in) :: number_density_m3
    real(dp), intent(in) :: temperature_k
    real(dp), intent(in) :: m_particle
    real(dp), intent(in) :: drift_velocity(3)
    real(dp), intent(in) :: box_min(3), box_max(3)
    character(len=*), intent(in) :: inject_face
    real(dp), intent(in) :: pos_low(3), pos_high(3)
    real(dp), intent(in) :: batch_duration
    real(dp), intent(in) :: w_particle
    real(dp), intent(inout) :: residual
    integer(i32), intent(out) :: n_macro
    real(dp), intent(in), optional :: vmin_normal
    real(dp), intent(in), optional :: kappa

    real(dp) :: inward_normal(3), gamma_in
    logical :: use_kappa

    if (w_particle <= 0.0_dp) error stop "macro-particle weight must be > 0"

    call resolve_face_geometry(box_min, box_max, inject_face, inward_normal=inward_normal)
    use_kappa = .false.
    if (present(kappa)) use_kappa = kappa > 1.5_dp
    if (use_kappa) then
      gamma_in = compute_inflow_flux_from_kappa( &
                 number_density_m3, temperature_k, m_particle, kappa, vmin_normal=vmin_normal &
                 )
    else
      gamma_in = compute_inflow_flux_from_drifting_maxwellian( &
                 number_density_m3, temperature_k, m_particle, drift_velocity, inward_normal, vmin_normal=vmin_normal &
                 )
    end if
    call carry_macro_particle_budget( &
      gamma_in, compute_face_area_from_bounds(inject_face, pos_low, pos_high), batch_duration, w_particle, residual, &
      n_macro &
      )
  end subroutine compute_macro_particles_for_batch

  !> flux × 面積 × バッチ時間を重みで割ったマクロ粒子数に前バッチの端数を足し、整数部を今バッチの数、
  !! 残りを次バッチへの端数にする。負の予算は 0 に切り上げる。入力の検査は呼出し元が行う。
  subroutine carry_macro_particle_budget(particle_flux_m2_s, area, batch_duration, w_particle, residual, n_macro)
    real(dp), intent(in) :: particle_flux_m2_s, area, batch_duration, w_particle
    real(dp), intent(inout) :: residual
    integer(i32), intent(out) :: n_macro
    real(dp) :: macro_budget

    macro_budget = residual + particle_flux_m2_s*area*batch_duration/w_particle
    if (macro_budget < 0.0_dp) macro_budget = 0.0_dp
    if (macro_budget > real(huge(0_i32), dp)) error stop "macro particle count exceeds integer range"
    n_macro = int(floor(macro_budget), i32)
    residual = macro_budget - real(n_macro, dp)
  end subroutine carry_macro_particle_budget

  !> 上流リザーバ境界から流入する粒子を 1 つ、counter-based 乱数で面注入としてサンプルする。
  !! 同じ (seed, counter) は常に同じ粒子を返すので、どの rank・thread が生成しても結果は同じ。
  !! 速度の法線成分は flux-weighted に draw 1、面内位置は draw 2, 3、熱速度は draw 100 以降を使う。
  !! @param[in] barrier_normal_energy 法線エネルギー障壁 `2 q Δφ / m` [`m^2/s^2`]（0 なら無し）。
  !! @param[in] vmin_normal 無限遠法線速度の下限 [m/s]。
  subroutine sample_reservoir_face_particle_counter( &
    box_min, box_max, inject_face, pos_low, pos_high, drift_velocity, m_particle, temperature_k, &
    barrier_normal_energy, vmin_normal, rng_seed, rng_counter, x, v, kappa &
    )
    real(dp), intent(in) :: box_min(3), box_max(3)
    character(len=*), intent(in) :: inject_face
    real(dp), intent(in) :: pos_low(3), pos_high(3), drift_velocity(3)
    real(dp), intent(in) :: m_particle, temperature_k, barrier_normal_energy, vmin_normal
    integer(i32), intent(in) :: rng_seed
    integer(i64), intent(in) :: rng_counter(:)
    real(dp), intent(out) :: x(3), v(3)
    real(dp), intent(in), optional :: kappa
    integer :: axis_n, axis_t1, axis_t2
    real(dp) :: boundary_value, inward_normal(3), sigma, u_n, vn_floor, vn_inf, vn(1), z(3, 1), uniform(3)
    real(dp) :: uniform_k(5), s_j, e_barrier_j, e_cut_j, e_gain_j, delta_en_j, en_inf_j, en_face_j, e_perp_j, v_perp, phi
    logical :: use_kappa

    call resolve_face_geometry(box_min, box_max, inject_face, axis_n, boundary_value, inward_normal)
    call resolve_face_axes(inject_face, axis_t1, axis_t2)
    if (m_particle <= 0.0_dp) error stop "particle mass [kg] must be > 0"
    if (temperature_k < 0.0_dp) error stop "temperature [K] must be >= 0"
    use_kappa = .false.
    if (present(kappa)) use_kappa = kappa > 1.5_dp

    if (use_kappa) then
      if (temperature_k <= 0.0_dp) error stop "distribution.kappa temperature [K] must be > 0"
      s_j = (kappa - 1.5_dp)*k_boltzmann*temperature_k
      e_barrier_j = 0.5_dp*m_particle*barrier_normal_energy
      e_cut_j = max(0.0_dp, e_barrier_j, 0.5_dp*m_particle*max(0.0_dp, vmin_normal)**2)
      e_gain_j = max(0.0_dp, e_cut_j - e_barrier_j)
      ! Draw 1: normal energy above bottleneck; draws 2-3: face position; draws 4-5: conditional 2D kappa tangential velocity.
      call counter_uniforms(rng_seed, rng_counter, 1_i64, uniform_k)
      delta_en_j = (s_j + e_cut_j)*expm1_dp(-log(max(1.0_dp - uniform_k(1), tiny(1.0_dp)))/(kappa - 1.0_dp))
      en_inf_j = e_cut_j + delta_en_j
      en_face_j = delta_en_j + e_gain_j
      e_perp_j = (s_j + en_inf_j)*expm1_dp(-log(max(1.0_dp - uniform_k(4), tiny(1.0_dp)))/kappa)
      v_perp = sqrt(max(0.0_dp, 2.0_dp*e_perp_j/m_particle))
      phi = 2.0_dp*pi*uniform_k(5)
      v = drift_velocity
      v(axis_n) = inward_normal(axis_n)*sqrt(max(0.0_dp, 2.0_dp*en_face_j/m_particle))
      v(axis_t1) = drift_velocity(axis_t1) + v_perp*cos(phi)
      v(axis_t2) = drift_velocity(axis_t2) + v_perp*sin(phi)
      x = 0.0_dp
      x(axis_n) = nearest(boundary_value, inward_normal(axis_n))
      x(axis_t1) = pos_low(axis_t1) + (pos_high(axis_t1) - pos_low(axis_t1))*uniform_k(2)
      x(axis_t2) = pos_low(axis_t2) + (pos_high(axis_t2) - pos_low(axis_t2))*uniform_k(3)
      return
    end if

    sigma = sqrt(k_boltzmann*temperature_k/m_particle)
    u_n = dot_product(drift_velocity, inward_normal)
    vn_floor = 0.0_dp
    if (barrier_normal_energy > 0.0_dp) vn_floor = sqrt(barrier_normal_energy)
    vn_floor = max(vn_floor, max(0.0_dp, vmin_normal))

    call sample_standard_normal(z, sigma_cutoff=default_velocity_sigma_cutoff, rng_seed=rng_seed, rng_counter=rng_counter)
    v = sigma*z(:, 1) + drift_velocity
    ! Draw 1 picks the normal speed and draws 2 and 3 the position on the face.
    call counter_uniforms(rng_seed, rng_counter, 1_i64, uniform)
    call sample_flux_weighted_normal_component( &
      u_n, sigma, vn, vmin_normal=vn_floor, sigma_cutoff=default_velocity_sigma_cutoff, uniform=uniform(1:1) &
      )
    ! A negative barrier (accelerating sheath) raises the normal speed.
    vn_inf = sqrt(max(0.0_dp, vn(1)*vn(1) - barrier_normal_energy))
    v(axis_n) = inward_normal(axis_n)*vn_inf

    x = 0.0_dp
    ! One representable step inward avoids a zero-time boundary event without an untracked flight segment.
    x(axis_n) = nearest(boundary_value, inward_normal(axis_n))
    x(axis_t1) = pos_low(axis_t1) + (pos_high(axis_t1) - pos_low(axis_t1))*uniform(2)
    x(axis_t2) = pos_low(axis_t2) + (pos_high(axis_t2) - pos_low(axis_t2))*uniform(3)
  end subroutine sample_reservoir_face_particle_counter

  !> 遠方エネルギーの bin 表で与えた流入を 1 粒子、counter-based 乱数で面注入としてサンプルする。
  !! draw 1 で bin を流束の累積から選び、draw 2 で bin 内のエネルギーを一様に、draw 3, 4 で面内位置を決める。
  !! 面での法線運動エネルギーは遠方エネルギーから障壁 `2 q Δφ / m` を差し引いた分で、接線速度は既定で Maxwell 分布
  !! （draw 100 以降）、`kappa > 1.5` 指定時は 3 次元 kappa 分布の条件付き接線分布（draw 5, 6）とする。
  !! @param[in] energy_edges_j 遠方エネルギーの bin 境界 [J]（昇順）。
  !! @param[in] cumulative_fraction 各 bin 上端までの流束の累積割合（最後は 1）。
  !! @param[in] barrier_normal_energy 法線エネルギー障壁 `2 q Δφ / m` [`m^2/s^2`]。
  subroutine sample_tabulated_face_particle_counter( &
    box_min, box_max, inject_face, pos_low, pos_high, drift_velocity, m_particle, temperature_k, &
    energy_edges_j, cumulative_fraction, barrier_normal_energy, rng_seed, rng_counter, x, v, kappa &
    )
    real(dp), intent(in) :: box_min(3), box_max(3)
    character(len=*), intent(in) :: inject_face
    real(dp), intent(in) :: pos_low(3), pos_high(3), drift_velocity(3)
    real(dp), intent(in) :: m_particle, temperature_k
    real(dp), intent(in) :: energy_edges_j(:), cumulative_fraction(:), barrier_normal_energy
    integer(i32), intent(in) :: rng_seed
    integer(i64), intent(in) :: rng_counter(:)
    real(dp), intent(out) :: x(3), v(3)
    real(dp), intent(in), optional :: kappa
    integer :: axis_n, axis_t1, axis_t2, bin, low, high
    real(dp) :: boundary_value, inward_normal(3), sigma, energy_j, z(3, 1), uniform(4), uniform_k(6)
    real(dp) :: s_j, vn_inf, u_n, en_wind_j, e_perp_j, v_perp, phi
    logical :: use_kappa

    call resolve_face_geometry(box_min, box_max, inject_face, axis_n, boundary_value, inward_normal)
    call resolve_face_axes(inject_face, axis_t1, axis_t2)
    use_kappa = .false.
    if (present(kappa)) use_kappa = kappa > 1.5_dp
    if (use_kappa) then
      call counter_uniforms(rng_seed, rng_counter, 1_i64, uniform_k)
      uniform = uniform_k(1:4)
    else
      sigma = sqrt(k_boltzmann*temperature_k/m_particle)
      call sample_standard_normal(z, sigma_cutoff=default_velocity_sigma_cutoff, rng_seed=rng_seed, rng_counter=rng_counter)
      v = sigma*z(:, 1) + drift_velocity
      call counter_uniforms(rng_seed, rng_counter, 1_i64, uniform)
    end if
    ! 累積割合が uniform(1) を超える最初の bin。
    low = 1
    high = size(cumulative_fraction)
    do while (low < high)
      bin = (low + high)/2
      if (cumulative_fraction(bin) > uniform(1)) then
        high = bin
      else
        low = bin + 1
      end if
    end do
    bin = low
    energy_j = energy_edges_j(bin) + (energy_edges_j(bin + 1) - energy_edges_j(bin))*uniform(2)
    if (use_kappa) then
      s_j = (kappa - 1.5_dp)*k_boltzmann*temperature_k
      vn_inf = sqrt(max(0.0_dp, 2.0_dp*energy_j/m_particle))
      u_n = dot_product(drift_velocity, inward_normal)
      en_wind_j = 0.5_dp*m_particle*(vn_inf - u_n)**2
      e_perp_j = (s_j + en_wind_j)*expm1_dp(-log(max(1.0_dp - uniform_k(5), tiny(1.0_dp)))/kappa)
      v_perp = sqrt(max(0.0_dp, 2.0_dp*e_perp_j/m_particle))
      phi = 2.0_dp*pi*uniform_k(6)
      v = drift_velocity
      v(axis_t1) = drift_velocity(axis_t1) + v_perp*cos(phi)
      v(axis_t2) = drift_velocity(axis_t2) + v_perp*sin(phi)
    end if
    v(axis_n) = inward_normal(axis_n)*sqrt(max(0.0_dp, 2.0_dp*energy_j/m_particle - barrier_normal_energy))

    x = 0.0_dp
    x(axis_n) = nearest(boundary_value, inward_normal(axis_n))
    x(axis_t1) = pos_low(axis_t1) + (pos_high(axis_t1) - pos_low(axis_t1))*uniform(3)
    x(axis_t2) = pos_low(axis_t2) + (pos_high(axis_t2) - pos_low(axis_t2))*uniform(4)
  end subroutine sample_tabulated_face_particle_counter

  !> 小さな y での桁落ちを避けて exp(y) - 1 を返す。
  pure real(dp) function expm1_dp(y) result(val)
    real(dp), intent(in) :: y

    if (abs(y) < 1.0e-5_dp) then
      val = y*(1.0_dp + y*(0.5_dp + y*(1.0_dp/6.0_dp + y/24.0_dp)))
    else
      val = exp(y) - 1.0_dp
    end if
  end function expm1_dp

  !> 標準正規分布の PDF を返す。
  !! @param[in] x 評価点。
  !! @return pdf 標準正規分布の確率密度。
  pure real(dp) function standard_normal_pdf(x) result(pdf)
    real(dp), intent(in) :: x
    real(dp), parameter :: inv_sqrt_2pi = 3.98942280401432678d-1

    pdf = inv_sqrt_2pi*exp(-0.5_dp*x*x)
  end function standard_normal_pdf

  !> 標準正規分布の CDF を返す。
  !! @param[in] x 評価点。
  !! @return cdf 標準正規分布の累積分布値。
  pure real(dp) function standard_normal_cdf(x) result(cdf)
    real(dp), intent(in) :: x
    real(dp), parameter :: inv_sqrt_2 = 7.07106781186547524d-1

    cdf = 0.5_dp*(1.0_dp + erf(x*inv_sqrt_2))
  end function standard_normal_cdf

  !> flux-weighted half-range 正規分布から法線速度をサンプルする。
  !! @param[in] mu 法線速度分布の平均ドリフト成分 [m/s]。
  !! @param[in] sigma 法線速度分布の標準偏差 [m/s]。
  !! @param[in] vmin_normal 法線速度の下限 [m/s]（省略時は 0）。
  !! @param[out] vn サンプリングした法線速度配列 [m/s]（常に非負）。
  !! @param[in] uniform 各要素の逆関数法に使う一様乱数 `uniform(size(vn))`。
  subroutine sample_flux_weighted_normal_component(mu, sigma, vn, vmin_normal, sigma_cutoff, uniform)
    real(dp), intent(in) :: mu, sigma
    real(dp), intent(in), optional :: vmin_normal
    real(dp), intent(in), optional :: sigma_cutoff
    real(dp), intent(out) :: vn(:)
    real(dp), intent(in) :: uniform(:)
    integer :: i
    real(dp) :: target, low, high, mid, vmin, cutoff, tail_min, target_tail, tail_high, width, tolerance

    if (size(vn) == 0) return
    vmin = 0.0_dp
    if (present(vmin_normal)) vmin = max(0.0_dp, vmin_normal)
    cutoff = default_velocity_sigma_cutoff
    if (present(sigma_cutoff)) cutoff = sigma_cutoff
    if (cutoff <= 0.0_dp) error stop "sigma_cutoff must be > 0"
    if (sigma <= 0.0_dp) then
      vn = max(mu, vmin)
      return
    end if
    tail_min = flux_weighted_normal_tail(vmin, mu, sigma)
    if (tail_min <= 0.0_dp) then
      vn = vmin
      return
    end if

    do i = 1, size(vn)
      target = uniform(i)
      target_tail = tail_min*(1.0_dp - target)
      low = vmin
      width = max(sigma, spacing(max(abs(vmin), sigma)))
      high = vmin + width
      tail_high = flux_weighted_normal_tail(high, mu, sigma)
      do while (tail_high > target_tail)
        width = 2.0_dp*width
        high = vmin + width
        if (.not. ieee_is_finite(high)) error stop "flux-weighted normal inverse survival bracket overflow"
        tail_high = flux_weighted_normal_tail(high, mu, sigma)
      end do
      tolerance = sqrt(epsilon(1.0_dp))*max(sigma, abs(vmin), abs(high), tiny(1.0_dp))
      do while ((high - low) > tolerance)
        mid = 0.5_dp*(low + high)
        if (flux_weighted_normal_tail(mid, mu, sigma) > target_tail) then
          low = mid
        else
          high = mid
        end if
      end do
      vn(i) = 0.5_dp*(low + high)
    end do
  end subroutine sample_flux_weighted_normal_component

  !> flux-weighted half-range 正規分布の CDF を返す。
  !! @param[in] vn 評価する法線速度 [m/s]。
  !! @param[in] mu 法線速度分布の平均ドリフト成分 [m/s]。
  !! @param[in] sigma 法線速度分布の標準偏差 [m/s]。
  !! @param[in] vmin_normal 法線速度の下限 [m/s]（省略時は 0）。
  !! @return cdf flux-weighted half-range 正規分布の累積分布値。
  pure real(dp) function flux_weighted_normal_cdf(vn, mu, sigma, vmin_normal) result(cdf)
    real(dp), intent(in) :: vn, mu, sigma
    real(dp), intent(in), optional :: vmin_normal
    real(dp) :: vmin, denom, num

    vmin = 0.0_dp
    if (present(vmin_normal)) vmin = max(0.0_dp, vmin_normal)
    if (vn <= vmin) then
      cdf = 0.0_dp
      return
    end if
    if (sigma <= 0.0_dp) then
      cdf = 1.0_dp
      return
    end if

    denom = flux_weighted_normal_tail(vmin, mu, sigma)
    if (denom <= tiny(1.0_dp)) then
      cdf = 1.0_dp
      return
    end if

    num = denom - flux_weighted_normal_tail(vn, mu, sigma)
    cdf = min(1.0_dp, max(0.0_dp, num/denom))
  end function flux_weighted_normal_cdf

  !> flux-weighted 正規分布の tail 積分 `∫[vmin,∞] v f(v) dv` を返す。
  !! @param[in] vmin 法線速度の下限 [m/s]。
  !! @param[in] mu 法線速度分布の平均ドリフト成分 [m/s]。
  !! @param[in] sigma 法線速度分布の標準偏差 [m/s]。
  !! @return tail tail 積分値 [m/s]。
  pure real(dp) function flux_weighted_normal_tail(vmin, mu, sigma) result(tail)
    real(dp), intent(in) :: vmin, mu, sigma
    real(dp) :: x, pdf, survival, residual

    if (sigma <= 0.0_dp) then
      if (mu >= vmin) then
        tail = mu
      else
        tail = 0.0_dp
      end if
      return
    end if

    x = (vmin - mu)/sigma
    pdf = standard_normal_pdf(x)
    survival = 0.5_dp*erfc(x*inv_sqrt_2)
    if (x > 8.0_dp) then
      residual = pdf*normal_tail_residual_ratio(x)
    else
      residual = pdf - x*survival
    end if
    tail = vmin*survival + sigma*max(0.0_dp, residual)
  end function flux_weighted_normal_tail

  !> `phi(x) - x Q(x) = phi(x) h(x)` の large-x 漸近係数を返す。
  pure real(dp) function normal_tail_residual_ratio(x) result(ratio)
    real(dp), intent(in) :: x
    real(dp) :: inv_x2, term, candidate, previous_abs
    integer :: order

    inv_x2 = 1.0_dp/(x*x)
    term = inv_x2
    ratio = term
    previous_abs = abs(term)
    do order = 2, 64
      term = -term*real(2*order - 1, dp)*inv_x2
      if (abs(term) >= previous_abs) exit
      candidate = ratio + term
      if (candidate <= 0.0_dp) exit
      ratio = candidate
      previous_abs = abs(term)
      if (abs(term) <= epsilon(1.0_dp)*abs(ratio)) exit
    end do
  end function normal_tail_residual_ratio

end module bem_injection_flux
