#!/usr/bin/env python3
"""Generate the unrolled order-4 M2L lane kernel (src/.../bem_coulomb_fmm_m2l_order4.f90)."""

from __future__ import annotations

import argparse
from pathlib import Path

ORDER = 4
LANES_DP = 4
LANES_SP = 8
BLOCK_DP = 7
BLOCK_SP = 9
OUTPUT = Path("src/physics/field_solver/fmm/internal/runtime/bem_coulomb_fmm_m2l_order4.f90")


def multi_indices(order: int) -> list[tuple[int, int, int]]:
    """Same order as build_multi_index_table: total degree, then the x and y exponents ascending."""
    return [
        (ax, ay, total - ax - ay)
        for total in range(order + 1)
        for ax in range(total + 1)
        for ay in range(total - ax + 1)
    ]


def _wrap_list(values: list[int], indent: str) -> str:
    lines = [", ".join(map(str, values[k : k + 16])) for k in range(0, len(values), 16)]
    return (", &\n" + indent).join(lines)


def _emit_accumulation(lanes: int, block_size: int, terms: list[list[str]]) -> list[str]:
    """acc(:, i) += sum_j coeff(:, j)*terms[i][j], block_size values of i at a time in registers."""
    out = []
    ncoef = len(terms)
    for base in range(0, ncoef, block_size):
        block = list(range(base, min(base + block_size, ncoef)))
        for k, i in enumerate(block):
            out.append(f"    acc{k + 1} = acc(:, {i + 1})")
        for j in range(len(terms[0])):
            for k, i in enumerate(block):
                out.append(f"    acc{k + 1} = acc{k + 1} + coeff(:, {j + 1})*{terms[i][j]}")
        for k, i in enumerate(block):
            out.append(f"    acc(:, {i + 1}) = acc{k + 1}")
    return out


def _emit_full_kernel(alpha: list, deriv: dict) -> list[str]:
    ncoef = len(alpha)
    terms = [[f"deriv(:, {deriv[tuple(a + b for a, b in zip(x, y))]})" for y in alpha] for x in alpha]
    names = ", ".join(f"acc{k + 1}" for k in range(BLOCK_DP))
    return [
        f"  !> dp {LANES_DP}-lane order-{ORDER} M2L kernel accumulating {BLOCK_DP} alphas in registers.",
        "  pure subroutine m2l_lane_step_order4(coeff, deriv, acc)",
        f"    real(dp), intent(in) :: coeff({LANES_DP}, {ncoef}), deriv({LANES_DP}, {len(deriv)})",
        f"    real(dp), intent(inout) :: acc({LANES_DP}, {ncoef})",
        f"    real(dp), dimension({LANES_DP}) :: {names}",
        "",
        *_emit_accumulation(LANES_DP, BLOCK_DP, terms),
        "  end subroutine m2l_lane_step_order4",
    ]


def _emit_harmonic_kernel(alpha: list, deriv: dict) -> list[str]:
    """Kernel over the z exponents 0 and 1 only; Laplace's equation gives the rest."""
    reduced = [a for a in alpha if a[2] <= 1]
    reduced_deriv = {g: k + 1 for k, g in enumerate(g for g in deriv if g[2] <= 1)}
    zz = {g: k + 1 for k, g in enumerate(g for g in deriv if g[2] == 2)}
    n, nd = len(reduced), len(reduced_deriv)

    def term(x: tuple[int, int, int], y: tuple[int, int, int]) -> str:
        g = tuple(a + b for a, b in zip(x, y))
        return f"deriv(:, {reduced_deriv[g]})" if g in reduced_deriv else f"deriv_zz(:, {zz[g]})"

    names = ", ".join(f"acc{k + 1}" for k in range(BLOCK_SP))
    out = [
        f"  !> sp {LANES_SP}-lane order-{ORDER} M2L kernel for a harmonic kernel (no softening).",
        "  !! coeff and acc hold the coefficients `m2l_harmonic_coef`, deriv the derivatives `m2l_harmonic_deriv`.",
        "  pure subroutine m2l_lane_step_order4_harmonic_sp(coeff, deriv, acc)",
        f"    real(sp), intent(in) :: coeff({LANES_SP}, {n}), deriv({LANES_SP}, {nd})",
        f"    real(sp), intent(inout) :: acc({LANES_SP}, {n})",
        f"    real(sp) :: deriv_zz({LANES_SP}, {len(zz)})",
        f"    real(sp), dimension({LANES_SP}) :: {names}",
        "",
    ]
    for (ax, ay, _), k in zz.items():
        i, j = reduced_deriv[(ax + 2, ay, 0)], reduced_deriv[(ax, ay + 2, 0)]
        out.append(f"    deriv_zz(:, {k}) = -(deriv(:, {i}) + deriv(:, {j}))")
    out += _emit_accumulation(LANES_SP, BLOCK_SP, [[term(x, y) for y in reduced] for x in reduced])
    out.append("  end subroutine m2l_lane_step_order4_harmonic_sp")
    return out


def _emit_harmonic_maps(alpha: list) -> list[str]:
    position = {a: k + 1 for k, a in enumerate(alpha)}
    high = sorted((a for a in alpha if a[2] >= 2), key=lambda a: (-a[2], position[a]))

    def neighbours(a: tuple[int, int, int]) -> tuple[int, int]:
        return position[(a[0] + 2, a[1], a[2] - 2)], position[(a[0], a[1] + 2, a[2] - 2)]

    out = [
        "  !> Fold the multipole coefficients with a z exponent of 2 or more into the others: d_zz = -(d_xx + d_yy).",
        "  pure subroutine m2l_fold_multipole_order4(coeff)",
        f"    real(dp), intent(inout) :: coeff({len(alpha)})",
        "",
    ]
    for a in high:
        for k in neighbours(a):
            out.append(f"    coeff({k}) = coeff({k}) - coeff({position[a]})")
    out += [
        "  end subroutine m2l_fold_multipole_order4",
        "",
        "  !> Fill the local coefficients with a z exponent of 2 or more from the others.",
        "  pure subroutine m2l_unfold_local_order4(local)",
        f"    real(dp), intent(inout) :: local({len(alpha)})",
        "",
    ]
    for a in reversed(high):
        i, j = neighbours(a)
        out.append(f"    local({position[a]}) = -(local({i}) + local({j}))")
    out.append("  end subroutine m2l_unfold_local_order4")
    return out


def generate() -> str:
    alpha = multi_indices(ORDER)
    deriv = {index: position + 1 for position, index in enumerate(multi_indices(2 * ORDER))}
    coef_idx = [k + 1 for k, a in enumerate(alpha) if a[2] <= 1]
    deriv_idx = [k for g, k in deriv.items() if g[2] <= 1]
    out = [
        "!> Generated by tools/generate_m2l_order4_kernel.py; do not edit.",
        f"!! 展開次数 {ORDER} の M2L の 1 step 分を、DP は {LANES_DP} lane、SP は {LANES_SP} lane 同時に足す。",
        f"!! DP は係数 {len(alpha)}・微分 {len(deriv)} をすべて使う。SP は softening のない 1/r が Laplace 方程式を満たすことを使い、",
        f"!! z の指数が 0 か 1 の係数 {len(coef_idx)}・微分 {len(deriv_idx)} だけで計算する（残りは d_zz = -(d_xx + d_yy) で決まる）。",
        "module bem_coulomb_fmm_m2l_order4",
        "  use bem_kinds, only: dp, sp, i32",
        "  implicit none",
        "  private",
        "",
        "  public :: m2l_lane_step_order4",
        "  public :: m2l_lane_step_order4_harmonic_sp",
        "  public :: m2l_fold_multipole_order4",
        "  public :: m2l_unfold_local_order4",
        "",
        f"  integer(i32), parameter, public :: m2l_harmonic_ncoef = {len(coef_idx)}_i32",
        f"  integer(i32), parameter, public :: m2l_harmonic_nderiv = {len(deriv_idx)}_i32",
        "  !> SP カーネルの k 番目の係数・微分が、全係数・全微分の並びの何番目か。",
        "  integer(i32), parameter, public :: m2l_harmonic_coef(m2l_harmonic_ncoef) = [ &",
        f"                                     {_wrap_list(coef_idx, ' ' * 37)}]",
        "  integer(i32), parameter, public :: m2l_harmonic_deriv(m2l_harmonic_nderiv) = [ &",
        f"                                     {_wrap_list(deriv_idx, ' ' * 37)}]",
        "",
        "contains",
        "",
        *_emit_full_kernel(alpha, deriv),
        "",
        *_emit_harmonic_kernel(alpha, deriv),
        "",
        *_emit_harmonic_maps(alpha),
        "",
        "end module bem_coulomb_fmm_m2l_order4",
        "",
    ]
    return "\n".join(out)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="fail if the generated kernel is stale")
    args = parser.parse_args()
    path = Path(__file__).resolve().parents[1] / OUTPUT
    text = generate()
    if args.check:
        if not path.exists() or path.read_text(encoding="utf-8") != text:
            raise SystemExit(f"{OUTPUT} is stale; run tools/generate_m2l_order4_kernel.py")
        return
    path.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    main()
