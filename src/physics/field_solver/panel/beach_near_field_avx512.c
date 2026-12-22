/* AVX-512 versions of the single-precision near-field sums of bem_panel_kernel.
 *
 * The Fortran loops there stay the reference and run on every other CPU. These versions exist because the
 * Intel compiler emits no FMA under -fp-model precise and its AVX-512 code generation is unusable in this
 * code (see env/camphor.env). The instruction set is enabled per function, so no compiler flag is needed.
 *
 * Every function returns 0 without touching its outputs when the CPU has no AVX-512; the caller then runs
 * the Fortran loop. */
#include <float.h>
#include <stdint.h>

#if defined(__x86_64__) && defined(__GNUC__)
/* fpm passes no flags for C sources. gcc would build this file at -O0, and icx at -O2 with value-unsafe math. */
#if defined(__clang__)
#pragma float_control(precise, on)
#else
#pragma GCC optimize("O2")
#endif
#include <immintrin.h>
#define AVX512 __attribute__((target("avx512f,avx512dq,fma")))
#define AVX512_INLINE static inline __attribute__((always_inline, target("avx512f,avx512dq,fma")))

static int avx512_supported(void) {
  return __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512dq");
}

/* n/d with the 14-bit reciprocal and one residual correction. */
AVX512_INLINE __m512 quotient(__m512 n, __m512 d) {
  const __m512 y = _mm512_rcp14_ps(d);
  const __m512 q = _mm512_mul_ps(n, y);
  return _mm512_fmadd_ps(_mm512_fnmadd_ps(q, d, n), y, q);
}

/* sqrt(x) from the 14-bit reciprocal root and one correction. NaN for x = 0. */
AVX512_INLINE __m512 root(__m512 x) {
  const __m512 y = _mm512_rsqrt14_ps(x);
  const __m512 s = _mm512_mul_ps(x, y);
  return _mm512_fmadd_ps(_mm512_fnmadd_ps(s, s, x), _mm512_mul_ps(y, _mm512_set1_ps(0.5f)), s);
}

AVX512_INLINE __m512 dot3(__m512 ax, __m512 ay, __m512 az, __m512 bx, __m512 by, __m512 bz) {
  return _mm512_fmadd_ps(az, bz, _mm512_fmadd_ps(ay, by, _mm512_mul_ps(ax, bx)));
}

/* log((s + e)/(s - e)) for 0 <= e < 0.99 s, as 2 atanh(f) + k log(2) with one division. */
AVX512_INLINE __m512 edge_log(__m512 e, __m512 s) {
  const __m512 one = _mm512_set1_ps(1.0f);
  const __m512 ratio = _mm512_mul_ps(_mm512_add_ps(s, e), _mm512_rcp14_ps(_mm512_sub_ps(s, e)));
  const __m512 k = _mm512_getexp_ps(_mm512_mul_ps(ratio, _mm512_set1_ps(1.41421356f)));
  const __m512 w = _mm512_scalef_ps(one, _mm512_sub_ps(_mm512_setzero_ps(), k));
  const __m512 wp = _mm512_add_ps(one, w), wm = _mm512_sub_ps(one, w);
  const __m512 f = quotient(_mm512_fmsub_ps(e, wp, _mm512_mul_ps(s, wm)),
                            _mm512_fmsub_ps(s, wp, _mm512_mul_ps(e, wm)));
  const __m512 z = _mm512_mul_ps(f, f);
  __m512 p = _mm512_fmadd_ps(z, _mm512_set1_ps(0.14285715f), _mm512_set1_ps(0.2f));
  p = _mm512_fmadd_ps(z, p, _mm512_set1_ps(0.33333334f));
  p = _mm512_fmadd_ps(z, p, one);
  return _mm512_fmadd_ps(_mm512_add_ps(f, f), p, _mm512_mul_ps(k, _mm512_set1_ps(0.69314718f)));
}

/* atan2(num, den) with the Cephes atanf polynomial and one division. */
AVX512_INLINE __m512 angle(__m512 num, __m512 den) {
  const __m512 zero = _mm512_setzero_ps();
  const __m512 y = _mm512_abs_ps(num), x = _mm512_abs_ps(den);
  const __mmask16 swap = _mm512_cmp_ps_mask(y, x, _CMP_GT_OQ);
  const __m512 hi = _mm512_max_ps(_mm512_max_ps(y, x), _mm512_set1_ps(FLT_MIN));
  const __m512 lo = _mm512_min_ps(y, x);
  const __mmask16 reduced = _mm512_cmp_ps_mask(lo, _mm512_mul_ps(hi, _mm512_set1_ps(0.414213562f)), _CMP_GT_OQ);
  const __m512 t = quotient(_mm512_mask_sub_ps(lo, reduced, lo, hi), _mm512_mask_add_ps(hi, reduced, lo, hi));
  const __m512 z = _mm512_mul_ps(t, t);
  __m512 p = _mm512_fmadd_ps(z, _mm512_set1_ps(8.05374449538e-2f), _mm512_set1_ps(-1.38776856032e-1f));
  p = _mm512_fmadd_ps(z, p, _mm512_set1_ps(1.99777106478e-1f));
  p = _mm512_fmadd_ps(z, p, _mm512_set1_ps(-3.33329491539e-1f));
  __m512 a = _mm512_fmadd_ps(_mm512_mul_ps(p, z), t, t);
  a = _mm512_mask_add_ps(a, reduced, a, _mm512_set1_ps(0.785398163f));
  a = _mm512_mask_sub_ps(a, swap, _mm512_set1_ps(1.570796327f), a);
  a = _mm512_mask_sub_ps(a, _mm512_cmp_ps_mask(den, zero, _CMP_LT_OQ), _mm512_set1_ps(3.141592654f), a);
  return _mm512_mask_sub_ps(a, _mm512_cmp_ps_mask(num, zero, _CMP_LT_OQ), zero, a);
}

/* Field sum of point charges (point_field_sum_soa_sp). */
AVX512 int beach_point_field_sum_avx512(int32_t count, const float *px, const float *py, const float *pz,
                                        const float *pq, const float *target, float *sum) {
  if (!avx512_supported()) return 0;
  const __m512 tx = _mm512_set1_ps(target[0]), ty = _mm512_set1_ps(target[1]), tz = _mm512_set1_ps(target[2]);
  const __m512 one = _mm512_set1_ps(1.0f), half = _mm512_set1_ps(0.5f);
  __m512 sx = _mm512_setzero_ps(), sy = sx, sz = sx;
  for (int32_t m = 0; m < count; m += 16) {
    const __mmask16 lanes = count - m >= 16 ? 0xffff : (__mmask16)((1u << (count - m)) - 1u);
    const __m512 dx = _mm512_sub_ps(tx, _mm512_maskz_loadu_ps(lanes, px + m));
    const __m512 dy = _mm512_sub_ps(ty, _mm512_maskz_loadu_ps(lanes, py + m));
    const __m512 dz = _mm512_sub_ps(tz, _mm512_maskz_loadu_ps(lanes, pz + m));
    const __m512 r2 = dot3(dx, dy, dz, dx, dy, dz);
    const __m512 y0 = _mm512_rsqrt14_ps(r2);
    const __m512 defect = _mm512_fnmadd_ps(_mm512_mul_ps(r2, y0), y0, one);
    const __m512 y = _mm512_fmadd_ps(_mm512_mul_ps(y0, half), defect, y0);
    const __m512 w = _mm512_mul_ps(_mm512_maskz_loadu_ps(lanes, pq + m), _mm512_mul_ps(_mm512_mul_ps(y, y), y));
    sx = _mm512_mask3_fmadd_ps(w, dx, sx, lanes);
    sy = _mm512_mask3_fmadd_ps(w, dy, sy, lanes);
    sz = _mm512_mask3_fmadd_ps(w, dz, sz, lanes);
  }
  sum[0] = _mm512_reduce_add_ps(sx);
  sum[1] = _mm512_reduce_add_ps(sy);
  sum[2] = _mm512_reduce_add_ps(sz);
  return 1;
}

/* Field sum of uniformly charged triangles (panel_field_sum_soa_sp). Panels whose plane or edge is too close
 * to the target are left out of the sum: left_out[m] is 1 for them, 0 for the others, and *any_left_out tells
 * whether there are any. */
AVX512 int beach_panel_field_sum_avx512(
    int32_t count, const float *vx1, const float *vy1, const float *vz1, const float *vx2, const float *vy2,
    const float *vz2, const float *vx3, const float *vy3, const float *vz3, const float *nx, const float *ny,
    const float *nz, const float *two_area, const float *plane_tol, const float *edge1, const float *edge2,
    const float *edge3, const float *ox1, const float *oy1, const float *oz1, const float *ox2, const float *oy2,
    const float *oz2, const float *ox3, const float *oy3, const float *oz3, const float *sigma, float edge_limit,
    const float *target, float *sum, int32_t *left_out, int32_t *any_left_out) {
  if (!avx512_supported()) return 0;
  const __m512 tx = _mm512_set1_ps(target[0]), ty = _mm512_set1_ps(target[1]), tz = _mm512_set1_ps(target[2]);
  const __m512 zero = _mm512_setzero_ps(), one = _mm512_set1_ps(1.0f), limit = _mm512_set1_ps(edge_limit);
  __m512 sx = zero, sy = zero, sz = zero;
  __mmask16 any = 0;
  for (int32_t m = 0; m < count; m += 16) {
    const __mmask16 lanes = count - m >= 16 ? 0xffff : (__mmask16)((1u << (count - m)) - 1u);
#define LOAD(a) _mm512_maskz_loadu_ps(lanes, (a) + m)
    const __m512 ax = _mm512_sub_ps(LOAD(vx1), tx), ay = _mm512_sub_ps(LOAD(vy1), ty), az = _mm512_sub_ps(LOAD(vz1), tz);
    const __m512 bx = _mm512_sub_ps(LOAD(vx2), tx), by = _mm512_sub_ps(LOAD(vy2), ty), bz = _mm512_sub_ps(LOAD(vz2), tz);
    const __m512 cx = _mm512_sub_ps(LOAD(vx3), tx), cy = _mm512_sub_ps(LOAD(vy3), ty), cz = _mm512_sub_ps(LOAD(vz3), tz);
    const __m512 n1 = LOAD(nx), n2 = LOAD(ny), n3 = LOAD(nz);
    const __m512 depth = dot3(ax, ay, az, n1, n2, n3); /* minus the height of the target over the panel */
    const __m512 ra = root(dot3(ax, ay, az, ax, ay, az));
    const __m512 rb = root(dot3(bx, by, bz, bx, by, bz));
    const __m512 rc = root(dot3(cx, cy, cz, cx, cy, cz));
    __m512 e1 = LOAD(edge1), e2 = LOAD(edge2), e3 = LOAD(edge3);
    __m512 s1 = _mm512_add_ps(ra, rb), s2 = _mm512_add_ps(rb, rc), s3 = _mm512_add_ps(rc, ra);
    __m512 num = _mm512_mul_ps(LOAD(two_area), depth);
    __m512 den = _mm512_mul_ps(rc, _mm512_fmadd_ps(ra, rb, dot3(ax, ay, az, bx, by, bz)));
    den = _mm512_fmadd_ps(ra, dot3(bx, by, bz, cx, cy, cz), den);
    den = _mm512_fmadd_ps(rb, dot3(cx, cy, cz, ax, ay, az), den);
    /* Ordered comparisons, so a target on a vertex (NaN root) is left out as well. */
    __mmask16 ok = _mm512_mask_cmp_ps_mask(lanes, _mm512_abs_ps(depth), LOAD(plane_tol), _CMP_GT_OQ);
    ok = _mm512_mask_cmp_ps_mask(ok, e1, _mm512_mul_ps(limit, s1), _CMP_LT_OQ);
    ok = _mm512_mask_cmp_ps_mask(ok, e2, _mm512_mul_ps(limit, s2), _CMP_LT_OQ);
    ok = _mm512_mask_cmp_ps_mask(ok, e3, _mm512_mul_ps(limit, s3), _CMP_LT_OQ);
    __m512 sig = LOAD(sigma);
    const __mmask16 out = _mm512_mask_cmp_ps_mask((__mmask16)(lanes & ~ok), sig, zero, _CMP_NEQ_UQ);
    any |= out;
    _mm512_mask_storeu_epi32(left_out + m, lanes, _mm512_maskz_set1_epi32(out, 1));
    sig = _mm512_maskz_mov_ps(ok, sig);
    num = _mm512_maskz_mov_ps(ok, num);
    den = _mm512_mask_mov_ps(one, ok, den);
    e1 = _mm512_maskz_mov_ps(ok, e1);
    e2 = _mm512_maskz_mov_ps(ok, e2);
    e3 = _mm512_maskz_mov_ps(ok, e3);
    s1 = _mm512_mask_mov_ps(one, ok, s1);
    s2 = _mm512_mask_mov_ps(one, ok, s2);
    s3 = _mm512_mask_mov_ps(one, ok, s3);
    const __m512 omega = _mm512_mul_ps(_mm512_set1_ps(-2.0f), angle(num, den));
    const __m512 l1 = edge_log(e1, s1), l2 = edge_log(e2, s2), l3 = edge_log(e3, s3);
    const __m512 fx = _mm512_fmadd_ps(LOAD(ox3), l3, _mm512_fmadd_ps(LOAD(ox2), l2, _mm512_fmadd_ps(LOAD(ox1), l1, _mm512_mul_ps(n1, omega))));
    const __m512 fy = _mm512_fmadd_ps(LOAD(oy3), l3, _mm512_fmadd_ps(LOAD(oy2), l2, _mm512_fmadd_ps(LOAD(oy1), l1, _mm512_mul_ps(n2, omega))));
    const __m512 fz = _mm512_fmadd_ps(LOAD(oz3), l3, _mm512_fmadd_ps(LOAD(oz2), l2, _mm512_fmadd_ps(LOAD(oz1), l1, _mm512_mul_ps(n3, omega))));
#undef LOAD
    sx = _mm512_fmadd_ps(sig, fx, sx);
    sy = _mm512_fmadd_ps(sig, fy, sy);
    sz = _mm512_fmadd_ps(sig, fz, sz);
  }
  sum[0] = _mm512_reduce_add_ps(sx);
  sum[1] = _mm512_reduce_add_ps(sy);
  sum[2] = _mm512_reduce_add_ps(sz);
  *any_left_out = any != 0;
  return 1;
}

#else

int beach_point_field_sum_avx512(int32_t count, const float *px, const float *py, const float *pz, const float *pq,
                                 const float *target, float *sum) {
  (void)count, (void)px, (void)py, (void)pz, (void)pq, (void)target, (void)sum;
  return 0;
}

int beach_panel_field_sum_avx512(
    int32_t count, const float *vx1, const float *vy1, const float *vz1, const float *vx2, const float *vy2,
    const float *vz2, const float *vx3, const float *vy3, const float *vz3, const float *nx, const float *ny,
    const float *nz, const float *two_area, const float *plane_tol, const float *edge1, const float *edge2,
    const float *edge3, const float *ox1, const float *oy1, const float *oz1, const float *ox2, const float *oy2,
    const float *oz2, const float *ox3, const float *oy3, const float *oz3, const float *sigma, float edge_limit,
    const float *target, float *sum, int32_t *left_out, int32_t *any_left_out) {
  (void)count, (void)vx1, (void)vy1, (void)vz1, (void)vx2, (void)vy2, (void)vz2, (void)vx3, (void)vy3, (void)vz3;
  (void)nx, (void)ny, (void)nz, (void)two_area, (void)plane_tol, (void)edge1, (void)edge2, (void)edge3;
  (void)ox1, (void)oy1, (void)oz1, (void)ox2, (void)oy2, (void)oz2, (void)ox3, (void)oy3, (void)oz3, (void)sigma;
  (void)edge_limit, (void)target, (void)sum, (void)left_out, (void)any_left_out;
  return 0;
}

#endif
