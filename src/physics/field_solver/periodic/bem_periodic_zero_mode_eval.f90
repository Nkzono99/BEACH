module bem_periodic_zero_mode_eval
  use bem_kinds, only: dp, i32
  use bem_constants, only: eps0
  use bem_periodic_zero_mode_plan, only: periodic_zero_mode_plan_type, periodic_zero_mode_state_type, &
                                         zero_mode_interval_origin, locate_zero_mode_interval, &
                                         zero_mode_charge_primitive
  implicit none
  private

  integer(i32), parameter, public :: zero_mode_trace_minus = -1_i32
  integer(i32), parameter, public :: zero_mode_trace_principal_value = 0_i32
  integer(i32), parameter, public :: zero_mode_trace_plus = 1_i32

  public :: eval_periodic_zero_mode
  public :: eval_periodic_zero_mode_field
  public :: eval_periodic_zero_mode_potential

contains

  subroutine eval_periodic_zero_mode(plan, state, z, trace, potential, field)
    type(periodic_zero_mode_plan_type), intent(in) :: plan
    type(periodic_zero_mode_state_type), intent(in) :: state
    real(dp), intent(in) :: z
    integer(i32), intent(in) :: trace
    real(dp), intent(out) :: potential, field
    real(dp) :: cumulative_charge, sheet_correction, primitive
    integer(i32) :: interval, breakpoint

    if (trace < zero_mode_trace_minus .or. trace > zero_mode_trace_plus) then
      error stop 'invalid periodic zero-mode trace.'
    end if
    if (z > plan%break_z(plan%nbreak) + &
        max(plan%height_tolerance, 8.0_dp*spacing(max(abs(z), abs(plan%break_z(plan%nbreak)))))) then
      field = state%e_bottom + state%total_charge/(eps0*plan%area_xy)
      primitive = state%primitive_at_break(plan%nbreak) + state%total_charge*(z - plan%break_z(plan%nbreak))
      potential = state%phi_gauge - state%e_bottom*(z - state%z_gauge) - &
                  (primitive - state%gauge_primitive)/(eps0*plan%area_xy)
      return
    end if
    call locate_zero_mode_interval(plan%break_z, plan%height_tolerance, z, interval, breakpoint)
    cumulative_charge = evaluate_polynomial( &
                        state%cumulative_charge_coeff(:, interval), z - zero_mode_interval_origin(plan%break_z, interval) &
                        )
    if (breakpoint > 0_i32) then
      sheet_correction = 0.5_dp*real(1_i32 - trace, dp)*state%sheet_charge(breakpoint)
      cumulative_charge = cumulative_charge - sheet_correction
    end if
    field = state%e_bottom + cumulative_charge/(eps0*plan%area_xy)
    primitive = zero_mode_charge_primitive(plan, state, z, interval)
    potential = state%phi_gauge - state%e_bottom*(z - state%z_gauge) - &
                (primitive - state%gauge_primitive)/(eps0*plan%area_xy)
  end subroutine eval_periodic_zero_mode

  subroutine eval_periodic_zero_mode_field(plan, state, z, trace, field)
    type(periodic_zero_mode_plan_type), intent(in) :: plan
    type(periodic_zero_mode_state_type), intent(in) :: state
    real(dp), intent(in) :: z
    integer(i32), intent(in) :: trace
    real(dp), intent(out) :: field
    real(dp) :: cumulative_charge, sheet_correction
    integer(i32) :: interval, breakpoint

    if (z > plan%break_z(plan%nbreak) + &
        max(plan%height_tolerance, 8.0_dp*spacing(max(abs(z), abs(plan%break_z(plan%nbreak)))))) then
      field = state%e_bottom + state%total_charge/(eps0*plan%area_xy)
      return
    end if
    call locate_zero_mode_interval(plan%break_z, plan%height_tolerance, z, interval, breakpoint)
    cumulative_charge = evaluate_polynomial( &
                        state%cumulative_charge_coeff(:, interval), z - zero_mode_interval_origin(plan%break_z, interval) &
                        )
    if (breakpoint > 0_i32) then
      sheet_correction = 0.5_dp*real(1_i32 - trace, dp)*state%sheet_charge(breakpoint)
      cumulative_charge = cumulative_charge - sheet_correction
    end if
    field = state%e_bottom + cumulative_charge/(eps0*plan%area_xy)
  end subroutine eval_periodic_zero_mode_field

  subroutine eval_periodic_zero_mode_potential(plan, state, z, potential)
    type(periodic_zero_mode_plan_type), intent(in) :: plan
    type(periodic_zero_mode_state_type), intent(in) :: state
    real(dp), intent(in) :: z
    real(dp), intent(out) :: potential
    real(dp) :: primitive
    integer(i32) :: interval, breakpoint

    if (z > plan%break_z(plan%nbreak) + &
        max(plan%height_tolerance, 8.0_dp*spacing(max(abs(z), abs(plan%break_z(plan%nbreak)))))) then
      primitive = state%primitive_at_break(plan%nbreak) + state%total_charge*(z - plan%break_z(plan%nbreak))
      potential = state%phi_gauge - state%e_bottom*(z - state%z_gauge) - &
                  (primitive - state%gauge_primitive)/(eps0*plan%area_xy)
      return
    end if
    call locate_zero_mode_interval(plan%break_z, plan%height_tolerance, z, interval, breakpoint)
    primitive = zero_mode_charge_primitive(plan, state, z, interval)
    potential = state%phi_gauge - state%e_bottom*(z - state%z_gauge) - &
                (primitive - state%gauge_primitive)/(eps0*plan%area_xy)
  end subroutine eval_periodic_zero_mode_potential

  pure real(dp) function evaluate_polynomial(coefficient, t) result(value)
    real(dp), intent(in) :: coefficient(3), t

    value = coefficient(1) + t*(coefficient(2) + t*coefficient(3))
  end function evaluate_polynomial

end module bem_periodic_zero_mode_eval
