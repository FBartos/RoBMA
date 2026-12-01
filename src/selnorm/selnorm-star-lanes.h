#ifndef ROBMA_SELNORM_STAR_LANES_H_
#define ROBMA_SELNORM_STAR_LANES_H_

// Lane operations of the zplot star kernels. Each kernel has one arithmetic
// body (selnorm-star-kernel.cc.inc), included once per lane with the lane's
// operations below: loads, stores, explicit fused multiply-adds, rounding
// barriers, comparisons and masks. The body holds the arithmetic, its order,
// its validity rules and its fallback policy, so every lane performs the same
// IEEE operations on each value; a lane changes only how many values one
// operation handles (one, four or eight; a two-wide lane can be added the same
// way). Every function that contains intrinsics carries its own target
// attribute (no target pragmas and no lambdas, which clang would compile for
// the default target), and the vector lanes are reached only through the star
// predicates of selnorm-tail.h (star_lane()).

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>

#include "selnorm-tail.h"

#if SELNORM_TAIL_HAS_AVX2
#define SELNORM_STAR_AVX2_TARGET __attribute__((target("avx2,fma")))
#define SELNORM_STAR_AVX512_TARGET __attribute__((target("avx512f,avx512dq,avx512vl,avx2,fma")))
#endif

namespace selnorm_star_lanes {

// One value at a time, in portable arithmetic.
struct Scalar {
  typedef double Value;
  typedef bool Mask;
  static constexpr int width = 1;

  static SELNORM_TAIL_INLINE Value zero() { return 0.0; }
  static SELNORM_TAIL_INLINE Value splat(double value) { return value; }
  static SELNORM_TAIL_INLINE Value load(const double *p) { return *p; }
  static SELNORM_TAIL_INLINE Value load_partial(const double *p, int lanes, double fill) {
    return lanes > 0 ? *p : fill;
  }
  static SELNORM_TAIL_INLINE void store(double *p, Value v) { *p = v; }
  static SELNORM_TAIL_INLINE void store_partial(double *p, int lanes, Value v) {
    if (lanes > 0) *p = v;
  }
  static SELNORM_TAIL_INLINE Value add(Value a, Value b) { return a + b; }
  static SELNORM_TAIL_INLINE Value subtract(Value a, Value b) { return a - b; }
  static SELNORM_TAIL_INLINE Value multiply(Value a, Value b) { return a * b; }
  static SELNORM_TAIL_INLINE Value divide(Value a, Value b) { return a / b; }
  // a * b + c with one rounding.
  static SELNORM_TAIL_INLINE Value fused(Value a, Value b, Value c) { return std::fma(a, b, c); }
  static SELNORM_TAIL_INLINE Value absolute(Value a) { return std::fabs(a); }
  // The value as rounded, kept apart from the operation that consumes it.
  static SELNORM_TAIL_INLINE Value separate(Value a) { return selnorm_tail::separate_rounding(a); }
  static SELNORM_TAIL_INLINE Mask less(Value a, Value b) { return a < b; }
  static SELNORM_TAIL_INLINE Mask less_equal(Value a, Value b) { return a <= b; }
  static SELNORM_TAIL_INLINE Mask greater(Value a, Value b) { return a > b; }
  static SELNORM_TAIL_INLINE Mask greater_equal(Value a, Value b) { return a >= b; }
  static SELNORM_TAIL_INLINE Mask equal(Value a, Value b) { return a == b; }
  static SELNORM_TAIL_INLINE Mask both(Mask a, Mask b) { return a && b; }
  static SELNORM_TAIL_INLINE Mask either(Mask a, Mask b) { return a || b; }
  // b and not a.
  static SELNORM_TAIL_INLINE Mask but_not(Mask a, Mask b) { return b && !a; }
  static SELNORM_TAIL_INLINE Mask constant(bool value) { return value; }
  static SELNORM_TAIL_INLINE Mask first(int lanes) { return lanes > 0; }
  static SELNORM_TAIL_INLINE bool any(Mask m) { return m; }
  static SELNORM_TAIL_INLINE unsigned bits(Mask m) { return m ? 1u : 0u; }
  // p[i] += v[i] in the lanes of m, which lie among the first `lanes`.
  static SELNORM_TAIL_INLINE void accumulate(double *p, int, Mask m, Value v) {
    if (m) *p += v;
  }
  static SELNORM_TAIL_INLINE Value gaussian_ordinate(Value t) {
    return selnorm_tail::scalar_kernel::gaussian_ordinate(t);
  }
};

#if SELNORM_TAIL_HAS_AVX2
// Four values in an AVX2 register; masks are all-ones lanes.
struct Avx2 {
  typedef __m256d Value;
  typedef __m256d Mask;
  static constexpr int width = 4;

  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value zero() { return _mm256_setzero_pd(); }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value splat(double value) {
    return _mm256_set1_pd(value);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Mask first(int lanes) {
    return _mm256_cmp_pd(_mm256_set_pd(3.0, 2.0, 1.0, 0.0), _mm256_set1_pd(static_cast<double>(lanes)),
      _CMP_LT_OQ);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value load(const double *p) {
    return _mm256_loadu_pd(p);
  }
  // The first `lanes` values, `fill` elsewhere; no memory past them is read.
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value load_partial(const double *p, int lanes,
      double fill) {
    if (lanes >= 4) return _mm256_loadu_pd(p);
    const __m256d active = first(lanes);
    return _mm256_blendv_pd(_mm256_set1_pd(fill), _mm256_maskload_pd(p, _mm256_castpd_si256(active)), active);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET void store(double *p, Value v) { _mm256_storeu_pd(p, v); }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET void store_partial(double *p, int lanes, Value v) {
    if (lanes >= 4) {
      _mm256_storeu_pd(p, v);
    } else {
      _mm256_maskstore_pd(p, _mm256_castpd_si256(first(lanes)), v);
    }
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value add(Value a, Value b) { return _mm256_add_pd(a, b); }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value subtract(Value a, Value b) {
    return _mm256_sub_pd(a, b);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value multiply(Value a, Value b) {
    return _mm256_mul_pd(a, b);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value divide(Value a, Value b) {
    return _mm256_div_pd(a, b);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value fused(Value a, Value b, Value c) {
    return _mm256_fmadd_pd(a, b, c);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value absolute(Value a) {
    return _mm256_andnot_pd(_mm256_set1_pd(-0.0), a);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value separate(Value a) {
    __asm__("" : "+x"(a));
    return a;
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Mask less(Value a, Value b) {
    return _mm256_cmp_pd(a, b, _CMP_LT_OQ);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Mask less_equal(Value a, Value b) {
    return _mm256_cmp_pd(a, b, _CMP_LE_OQ);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Mask greater(Value a, Value b) {
    return _mm256_cmp_pd(a, b, _CMP_GT_OQ);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Mask greater_equal(Value a, Value b) {
    return _mm256_cmp_pd(a, b, _CMP_GE_OQ);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Mask equal(Value a, Value b) {
    return _mm256_cmp_pd(a, b, _CMP_EQ_OQ);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Mask both(Mask a, Mask b) { return _mm256_and_pd(a, b); }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Mask either(Mask a, Mask b) { return _mm256_or_pd(a, b); }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Mask but_not(Mask a, Mask b) {
    return _mm256_andnot_pd(a, b);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Mask constant(bool value) {
    return _mm256_castsi256_pd(_mm256_set1_epi64x(value ? -1 : 0));
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET bool any(Mask m) { return _mm256_movemask_pd(m) != 0; }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET unsigned bits(Mask m) {
    return static_cast<unsigned>(_mm256_movemask_pd(m));
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET void accumulate(double *p, int lanes, Mask m,
      Value v) {
    if (lanes >= 4) {
      const __m256d old = _mm256_loadu_pd(p);
      _mm256_storeu_pd(p, _mm256_blendv_pd(old, _mm256_add_pd(old, v), m));
    } else {
      const __m256i chosen = _mm256_castpd_si256(m);
      _mm256_maskstore_pd(p, chosen, _mm256_add_pd(_mm256_maskload_pd(p, chosen), v));
    }
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value gaussian_ordinate(Value t) {
    return selnorm_tail::vector_kernel::gaussian_ordinate(t);
  }
};

// Eight values in an AVX-512 register; masks are mask registers.
struct Avx512 {
  typedef __m512d Value;
  typedef __mmask8 Mask;
  static constexpr int width = 8;

  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value zero() { return _mm512_setzero_pd(); }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value splat(double value) {
    return _mm512_set1_pd(value);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Mask first(int lanes) {
    return lanes >= 8 ? static_cast<__mmask8>(0xFF) : static_cast<__mmask8>((1u << lanes) - 1u);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value load(const double *p) {
    return _mm512_loadu_pd(p);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value load_partial(const double *p, int lanes,
      double fill) {
    return _mm512_mask_loadu_pd(_mm512_set1_pd(fill), first(lanes), p);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET void store(double *p, Value v) {
    _mm512_storeu_pd(p, v);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET void store_partial(double *p, int lanes, Value v) {
    _mm512_mask_storeu_pd(p, first(lanes), v);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value add(Value a, Value b) {
    return _mm512_add_pd(a, b);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value subtract(Value a, Value b) {
    return _mm512_sub_pd(a, b);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value multiply(Value a, Value b) {
    return _mm512_mul_pd(a, b);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value divide(Value a, Value b) {
    return _mm512_div_pd(a, b);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value fused(Value a, Value b, Value c) {
    return _mm512_fmadd_pd(a, b, c);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value absolute(Value a) { return _mm512_abs_pd(a); }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value separate(Value a) {
    __asm__("" : "+v"(a));
    return a;
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Mask less(Value a, Value b) {
    return _mm512_cmp_pd_mask(a, b, _CMP_LT_OQ);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Mask less_equal(Value a, Value b) {
    return _mm512_cmp_pd_mask(a, b, _CMP_LE_OQ);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Mask greater(Value a, Value b) {
    return _mm512_cmp_pd_mask(a, b, _CMP_GT_OQ);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Mask greater_equal(Value a, Value b) {
    return _mm512_cmp_pd_mask(a, b, _CMP_GE_OQ);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Mask equal(Value a, Value b) {
    return _mm512_cmp_pd_mask(a, b, _CMP_EQ_OQ);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Mask both(Mask a, Mask b) {
    return static_cast<__mmask8>(a & b);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Mask either(Mask a, Mask b) {
    return static_cast<__mmask8>(a | b);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Mask but_not(Mask a, Mask b) {
    return static_cast<__mmask8>(~a & b);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Mask constant(bool value) {
    return value ? static_cast<__mmask8>(0xFF) : static_cast<__mmask8>(0);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET bool any(Mask m) { return m != 0; }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET unsigned bits(Mask m) {
    return static_cast<unsigned>(m);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET void accumulate(double *p, int, Mask m, Value v) {
    _mm512_mask_storeu_pd(p, m, _mm512_add_pd(_mm512_maskz_loadu_pd(m, p), v));
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value gaussian_ordinate(Value t) {
    return selnorm_tail::wide_kernel::gaussian_ordinate(t);
  }
};
#endif

}  // namespace selnorm_star_lanes

#endif
