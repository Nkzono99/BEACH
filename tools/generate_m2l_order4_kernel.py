#!/usr/bin/env python3
"""Generate the unrolled order-4 M2L lane kernels.

bem_coulomb_fmm_m2l_order4.f90 holds the portable kernels, beach_m2l_order4_avx512.c the AVX-512 one."""

from __future__ import annotations

import argparse
from pathlib import Path

ORDER = 4
LANES_DP = 4
LANES_SP = 8
PREFETCH_STEPS = 2
BLOCK_DP = 7
BLOCK_SP = 9
OUTPUT = Path("src/physics/field_solver/fmm/internal/runtime/bem_coulomb_fmm_m2l_order4.f90")
OUTPUT_AVX512 = OUTPUT.with_name("beach_m2l_order4_avx512.c")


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
        "  use, intrinsic :: iso_c_binding, only: c_int",
        "  use bem_kinds, only: dp, sp, i32",
        "  implicit none",
        "  private",
        "",
        "  public :: m2l_lane_step_order4",
        "  public :: m2l_lane_step_order4_harmonic_sp",
        "  public :: m2l_group_order4_avx512",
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
        f"  !> {LANES_SP} 個の target node の全 step を足す AVX-512 の SP カーネル（{OUTPUT_AVX512.name}）。source は step ごとの",
        "  !! source node（組がなければ 0）、multipole は折り畳んだ係数。CPU に AVX-512 がなければ何も書かずに 0 を返す。",
        "  interface",
        "    integer(c_int) function m2l_group_order4_avx512(nstep, source, multipole, active, deriv, acc) &",
        "      bind(C, name='beach_m2l_group_order4_avx512')",
        "      import :: c_int, sp, i32, m2l_harmonic_ncoef, m2l_harmonic_nderiv",
        "      integer(i32), intent(in), value :: nstep",
        f"      integer(i32), intent(in) :: source({LANES_SP}, *), active(*)",
        f"      real(sp), intent(in) :: multipole(m2l_harmonic_ncoef, *), deriv({LANES_SP}, m2l_harmonic_nderiv, *)",
        f"      real(sp), intent(inout) :: acc({LANES_SP}, m2l_harmonic_ncoef)",
        "    end function m2l_group_order4_avx512",
        "  end interface",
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


def generate_avx512() -> str:
    alpha = [a for a in multi_indices(ORDER) if a[2] <= 1]
    full_deriv = multi_indices(2 * ORDER)
    deriv = {g: k for k, g in enumerate(g for g in full_deriv if g[2] <= 1)}
    zz = {g: k for k, g in enumerate(g for g in full_deriv if g[2] == 2)}
    n = len(alpha)

    def term(x: tuple[int, int, int], y: tuple[int, int, int]) -> str:
        g = tuple(a + b for a, b in zip(x, y))
        return f"D({deriv[g]})" if g in deriv else f"zz[{zz[g]}]"

    out = [
        "/* Generated by tools/generate_m2l_order4_kernel.py; do not edit.",
        " *",
        f" * AVX-512 version of the harmonic order-{ORDER} M2L of bem_coulomb_fmm_m2l_order4, for all steps of one group of",
        f" * {LANES_SP} target nodes. It works on {LANES_SP} lanes like the Fortran kernel, but keeps the {n} sums in registers over",
        " * the whole group and uses FMA, which the Intel compiler does not emit under -fp-model precise. */",
        "#include <stdint.h>",
        "",
        "#if defined(__x86_64__) && defined(__GNUC__)",
        "/* fpm passes no flags for C sources. gcc would build this file at -O0, and icx at -O2 with value-unsafe math. */",
        "#if defined(__clang__)",
        "#pragma float_control(precise, on)",
        "#else",
        '#pragma GCC optimize("O2")',
        "#endif",
        "#include <immintrin.h>",
        '#define AVX512 __attribute__((target("avx512f,avx512vl,fma")))',
        '#define AVX512_INLINE static inline __attribute__((always_inline, target("avx512f,avx512vl,fma")))',
        "",
        f"static const float no_source[{n}];",
        "",
        "/* out[k] = (rows[0][k], ..., rows[7][k]) for k = 0..7. */",
        "AVX512_INLINE void transpose8(const float *const *rows, int offset, __m256 *out) {",
        "  __m256 half[8], pair[8];",
        "  for (int i = 0; i < 4; ++i) {",
        "    half[i] = _mm256_insertf128_ps(_mm256_castps128_ps256(_mm_loadu_ps(rows[i] + offset)),",
        "                                   _mm_loadu_ps(rows[i + 4] + offset), 1);",
        "    half[i + 4] = _mm256_insertf128_ps(_mm256_castps128_ps256(_mm_loadu_ps(rows[i] + offset + 4)),",
        "                                       _mm_loadu_ps(rows[i + 4] + offset + 4), 1);",
        "  }",
        "  for (int i = 0; i < 8; i += 4) {",
        "    pair[i] = _mm256_unpacklo_ps(half[i], half[i + 1]);",
        "    pair[i + 1] = _mm256_unpackhi_ps(half[i], half[i + 1]);",
        "    pair[i + 2] = _mm256_unpacklo_ps(half[i + 2], half[i + 3]);",
        "    pair[i + 3] = _mm256_unpackhi_ps(half[i + 2], half[i + 3]);",
        "    out[i] = _mm256_shuffle_ps(pair[i], pair[i + 2], 0x44);",
        "    out[i + 1] = _mm256_shuffle_ps(pair[i], pair[i + 2], 0xee);",
        "    out[i + 2] = _mm256_shuffle_ps(pair[i + 1], pair[i + 3], 0x44);",
        "    out[i + 3] = _mm256_shuffle_ps(pair[i + 1], pair[i + 3], 0xee);",
        "  }",
        "}",
        "",
        "/* acc(8, n) = sum over the steps of coeff*deriv. source(8, nstep) holds 1-based node numbers (0: no pair),",
        " * multipole(n, nnode) the folded coefficients, active(nnode) whether a node has any, and deriv(8, nderiv, nstep)",
        " * the derivatives. Returns 0 without touching acc when the CPU has no AVX-512. */",
        "AVX512 int beach_m2l_group_order4_avx512(int32_t nstep, const int32_t *source, const float *multipole,",
        "                                         const int32_t *active, const float *deriv, float *acc) {",
        '  if (!__builtin_cpu_supports("avx512f") || !__builtin_cpu_supports("avx512vl")) return 0;',
    ]
    zero = "_mm256_setzero_ps()"
    out += [f"  __m256 a{i} = {zero};" for i in range(n)]
    out += [
        f"  for (int32_t step = 0; step < nstep; ++step, source += {LANES_SP}, deriv += {LANES_SP * len(deriv)}) {{",
        f"    const float *rows[{LANES_SP}];",
        f"    __m256 c[{n}], zz[{len(zz)}];",
        "    int any = 0;",
        f"    for (int lane = 0; lane < {LANES_SP}; ++lane) {{",
        "      const int32_t node = source[lane];",
        "      const int used = node > 0 && active[node - 1] != 0;",
        f"      rows[lane] = used ? multipole + {n} * (int64_t)(node - 1) : no_source;",
        "      any |= used;",
        "    }",
        "    if (!any) continue;",
    ]
    out += [f"    transpose8(rows, {k}, c + {k});" for k in range(0, n - 1, 8)]
    last = ", ".join(f"rows[{lane}][{n - 1}]" for lane in range(LANES_SP))
    out += [
        f"    c[{n - 1}] = _mm256_setr_ps({last});",
        f"#define D(k) _mm256_loadu_ps(deriv + {LANES_SP} * (k))",
        "#define ADD(i, d) a##i = _mm256_fmadd_ps(c_j, d, a##i)",
        "    /* The table does not fit in the caches. Two steps ahead, one line at a time. */",
        "/* Without this the compiler loads the derivatives early and spills them; the sums already fill many registers. */",
        '#define KEEP_ORDER __asm__ __volatile__("" : : : "memory")',
        f"    for (int k = 0; k < {LANES_SP * len(deriv)}; k += 16)",
        f"      _mm_prefetch((const char *)(deriv + {PREFETCH_STEPS * LANES_SP * len(deriv)} + k), _MM_HINT_T0);",
        "    const __m256 sign = _mm256_set1_ps(-0.0f);",
    ]
    for (ax, ay, _), k in zz.items():
        i, j = deriv[(ax + 2, ay, 0)], deriv[(ax, ay + 2, 0)]
        out.append(f"    zz[{k}] = _mm256_xor_ps(sign, _mm256_add_ps(D({i}), D({j})));")
    for j, y in enumerate(alpha):
        out.append("    {")
        out.append("      KEEP_ORDER;")
        out.append(f"      const __m256 c_j = c[{j}];")
        out += [f"      ADD({i}, {term(x, y)});" for i, x in enumerate(alpha)]
        out.append("    }")
    out += ["#undef D", "#undef ADD", "#undef KEEP_ORDER", "  }"]
    out += [f"  _mm256_storeu_ps(acc + {LANES_SP * i}, a{i});" for i in range(n)]
    out += [
        "  return 1;",
        "}",
        "",
        "#else",
        "",
        "int beach_m2l_group_order4_avx512(int32_t nstep, const int32_t *source, const float *multipole,",
        "                                  const int32_t *active, const float *deriv, float *acc) {",
        "  (void)nstep, (void)source, (void)multipole, (void)active, (void)deriv, (void)acc;",
        "  return 0;",
        "}",
        "",
        "#endif",
        "",
    ]
    return "\n".join(out)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="fail if the generated kernel is stale")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    for output, text in ((OUTPUT, generate()), (OUTPUT_AVX512, generate_avx512())):
        path = root / output
        if not args.check:
            path.write_text(text, encoding="utf-8")
        elif not path.exists() or path.read_text(encoding="utf-8") != text:
            raise SystemExit(f"{output} is stale; run tools/generate_m2l_order4_kernel.py")


if __name__ == "__main__":
    main()
