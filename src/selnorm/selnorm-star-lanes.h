#ifndef ROBMA_SELNORM_STAR_LANES_H_
#define ROBMA_SELNORM_STAR_LANES_H_

// Lane operations of the zplot star kernels. Each kernel has one arithmetic
// body (selnorm-star-kernel.cc.inc), included once per lane with the lane's
// operations below: loads, stores, explicit fused multiply-adds, rounding
// barriers, comparisons and masks. The body holds the arithmetic, its order,
// its validity rules and its fallback policy, so every lane performs the same
// IEEE operations on each value; a lane changes only how many values one
// operation handles (one; two for NEON; four for AVX2; eight for AVX-512).
// Every function that contains intrinsics carries its own target attribute
// (no target pragmas and no lambdas, which clang would compile for the default
// target), and the vector lanes are reached only through the star predicates
// of selnorm-tail.h (star_lane()). The AVX2 lane compiles under GCC and clang
// alike on x86-64 (SELNORM_STAR_HAS_X86), the AVX-512 lane under GCC only
// (SELNORM_STAR_HAS_AVX512: no 512-bit type, intrinsic or "+v" barrier reaches
// clang), the NEON lane under either on AArch64 (SELNORM_STAR_HAS_NEON); so do
// the tail-kernel copies they evaluate the exponential, the Gaussian ordinate
// and the rational upper tail with (below), which use the lanes' own
// attributes instead of the GCC target regions of selnorm-tail.h.

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>

#include "selnorm-cdf-table-data.h"
#include "selnorm-fma.h"
#include "selnorm-tail.h"

#if SELNORM_STAR_HAS_X86
#include <immintrin.h>
#define SELNORM_STAR_AVX2_TARGET __attribute__((target("avx2,fma")))
#if SELNORM_STAR_HAS_AVX512
#define SELNORM_STAR_AVX512_TARGET __attribute__((target("avx512f,avx512dq,avx512vl,avx2,fma")))
#endif

namespace selnorm_tail {

// The tail kernel's lane operations for the star lanes, operation for
// operation those of VectorLane and WideLane in selnorm-tail.h, with the star
// lanes' target attributes.
struct StarAvx2Lane {
  typedef __m256d Value;
  typedef __m256d Mask;
  static constexpr bool compensated_ordinate = true;

  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value splat(double value) { return _mm256_set1_pd(value); }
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
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value round_nearest(Value a) {
    return _mm256_round_pd(a, _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value power_of_two(Value exponent) {
    const __m256i wide = _mm256_cvtepi32_epi64(_mm256_cvtpd_epi32(exponent));
    return _mm256_castsi256_pd(_mm256_slli_epi64(_mm256_add_epi64(wide, _mm256_set1_epi64x(1023)), 52));
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value sixteenth(Value a) {
    return _mm256_mul_pd(_mm256_round_pd(_mm256_mul_pd(a, _mm256_set1_pd(16.0)),
      _MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC), _mm256_set1_pd(0.0625));
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Mask less_equal(Value a, Value b) {
    return _mm256_cmp_pd(a, b, _CMP_LE_OQ);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Mask greater(Value a, Value b) {
    return _mm256_cmp_pd(a, b, _CMP_GT_OQ);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value select(Mask mask, Value when_true, Value when_false) {
    return _mm256_blendv_pd(when_false, when_true, mask);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET bool any(Mask mask) { return _mm256_movemask_pd(mask) != 0; }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Mask negate(Mask mask) {
    return _mm256_xor_pd(mask, _mm256_castsi256_pd(_mm256_set1_epi64x(-1)));
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Mask conjunction(Mask left, Mask right) {
    return _mm256_and_pd(left, right);
  }
};

#if SELNORM_STAR_HAS_AVX512
struct StarAvx512Lane {
  typedef __m512d Value;
  typedef __mmask8 Mask;
  static constexpr bool compensated_ordinate = true;

  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value splat(double value) { return _mm512_set1_pd(value); }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value add(Value a, Value b) { return _mm512_add_pd(a, b); }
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
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value absolute(Value a) {
    return _mm512_andnot_pd(_mm512_set1_pd(-0.0), a);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value round_nearest(Value a) {
    return _mm512_roundscale_pd(a, _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value power_of_two(Value exponent) {
    const __m512i wide = _mm512_cvtpd_epi64(exponent);
    return _mm512_castsi512_pd(_mm512_slli_epi64(_mm512_add_epi64(wide, _mm512_set1_epi64(1023)), 52));
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value sixteenth(Value a) {
    return _mm512_mul_pd(_mm512_roundscale_pd(_mm512_mul_pd(a, _mm512_set1_pd(16.0)),
      _MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC), _mm512_set1_pd(0.0625));
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Mask less_equal(Value a, Value b) {
    return _mm512_cmp_pd_mask(a, b, _CMP_LE_OQ);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Mask greater(Value a, Value b) {
    return _mm512_cmp_pd_mask(a, b, _CMP_GT_OQ);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value select(Mask mask, Value when_true,
      Value when_false) {
    return _mm512_mask_blend_pd(mask, when_false, when_true);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET bool any(Mask mask) { return mask != 0; }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Mask negate(Mask mask) { return static_cast<Mask>(~mask); }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Mask conjunction(Mask left, Mask right) {
    return left & right;
  }
};
#endif

namespace star_avx2_kernel {
#define SELNORM_TAIL_LANE StarAvx2Lane
#define SELNORM_TAIL_TARGET SELNORM_STAR_AVX2_TARGET
#include "selnorm-tail-kernel.cc.inc"
#undef SELNORM_TAIL_TARGET
#undef SELNORM_TAIL_LANE
}
#if SELNORM_STAR_HAS_AVX512
namespace star_avx512_kernel {
#define SELNORM_TAIL_LANE StarAvx512Lane
#define SELNORM_TAIL_TARGET SELNORM_STAR_AVX512_TARGET
#include "selnorm-tail-kernel.cc.inc"
#undef SELNORM_TAIL_TARGET
#undef SELNORM_TAIL_LANE
}
#endif

}  // namespace selnorm_tail
#endif

#if SELNORM_STAR_HAS_NEON
#include <arm_neon.h>
// Advanced SIMD is part of the AArch64 base architecture: the NEON lane needs
// no target attribute.
#define SELNORM_STAR_NEON_TARGET

namespace selnorm_tail {

// The tail kernel's lane operations for the NEON star lane, two doubles in an
// Advanced SIMD register, operation for operation those of StarAvx2Lane.
struct StarNeonLane {
  typedef float64x2_t Value;
  typedef uint64x2_t Mask;
  static constexpr bool compensated_ordinate = true;

  static SELNORM_TAIL_INLINE Value splat(double value) { return vdupq_n_f64(value); }
  static SELNORM_TAIL_INLINE Value add(Value a, Value b) { return vaddq_f64(a, b); }
  static SELNORM_TAIL_INLINE Value subtract(Value a, Value b) { return vsubq_f64(a, b); }
  static SELNORM_TAIL_INLINE Value multiply(Value a, Value b) { return vmulq_f64(a, b); }
  static SELNORM_TAIL_INLINE Value divide(Value a, Value b) { return vdivq_f64(a, b); }
  // a * b + c in one rounding: FMLA computes c + a * b.
  static SELNORM_TAIL_INLINE Value fused(Value a, Value b, Value c) { return vfmaq_f64(c, a, b); }
  static SELNORM_TAIL_INLINE Value absolute(Value a) { return vabsq_f64(a); }
  // Ties to even (FRINTN), as _MM_FROUND_TO_NEAREST_INT.
  static SELNORM_TAIL_INLINE Value round_nearest(Value a) { return vrndnq_f64(a); }
  // The exponent is integral, so the truncating conversion (FCVTZS) is exact,
  // as AVX2's conversion in the current rounding mode is.
  static SELNORM_TAIL_INLINE Value power_of_two(Value exponent) {
    return vreinterpretq_f64_s64(vshlq_n_s64(vaddq_s64(vcvtq_s64_f64(exponent), vdupq_n_s64(1023)), 52));
  }
  // Truncation toward zero (FRINTZ) of 16 a, times 1/16.
  static SELNORM_TAIL_INLINE Value sixteenth(Value a) {
    return vmulq_f64(vrndq_f64(vmulq_f64(a, vdupq_n_f64(16.0))), vdupq_n_f64(0.0625));
  }
  static SELNORM_TAIL_INLINE Mask less_equal(Value a, Value b) { return vcleq_f64(a, b); }
  static SELNORM_TAIL_INLINE Mask greater(Value a, Value b) { return vcgtq_f64(a, b); }
  static SELNORM_TAIL_INLINE Value select(Mask mask, Value when_true, Value when_false) {
    return vbslq_f64(mask, when_true, when_false);
  }
  static SELNORM_TAIL_INLINE bool any(Mask mask) {
    return (vgetq_lane_u64(mask, 0) | vgetq_lane_u64(mask, 1)) != 0;
  }
  static SELNORM_TAIL_INLINE Mask negate(Mask mask) { return veorq_u64(mask, vdupq_n_u64(~UINT64_C(0))); }
  static SELNORM_TAIL_INLINE Mask conjunction(Mask left, Mask right) { return vandq_u64(left, right); }
};

namespace star_neon_kernel {
#define SELNORM_TAIL_LANE StarNeonLane
#define SELNORM_TAIL_TARGET SELNORM_STAR_NEON_TARGET
#include "selnorm-tail-kernel.cc.inc"
#undef SELNORM_TAIL_TARGET
#undef SELNORM_TAIL_LANE
}

}  // namespace selnorm_tail
#endif

namespace selnorm_star_lanes {

// 1/sqrt(2) rounded to double: the value of M_SQRT1_2, which strict ISO C++
// headers need not define.
constexpr double inverse_sqrt_two = 0x1.6a09e667f3bcdp-1;

// One value at a time, in portable arithmetic.
struct Scalar {
  typedef double Value;
  typedef bool Mask;
  static constexpr int width = 1;
  static constexpr int id = 0;  // the lane number of star_lane()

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
  // a * b + c through std::fma, as the scalar loop of upper_tail_affine and
  // the star path's original scalar ordinates form it (MinGW's library fma is
  // not correctly rounded and can differ from the hardware one by more than
  // the last bit where the sum cancels, so each quantity keeps its own
  // routine).
  static SELNORM_TAIL_INLINE Value fused(Value a, Value b, Value c) { return std::fma(a, b, c); }
  // The same through selnorm_fma, as stable_affine_score forms the bounded
  // normalizers' score (hardware where the CPU has it).
  static SELNORM_TAIL_INLINE Value fused_score(Value a, Value b, Value c) { return selnorm_fma(a, b, c); }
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
  static SELNORM_TAIL_INLINE Value negate(Value a) { return -a; }
  // MINPD and MAXPD: the second operand unless the first compares below/above.
  static SELNORM_TAIL_INLINE Value minimum(Value a, Value b) { return a < b ? a : b; }
  static SELNORM_TAIL_INLINE Value maximum(Value a, Value b) { return a > b ? a : b; }
  static SELNORM_TAIL_INLINE Value truncate(Value a) { return std::trunc(a); }
  static SELNORM_TAIL_INLINE Value select(Mask m, Value a, Value b) { return m ? a : b; }
  static SELNORM_TAIL_INLINE Mask finite(Value a) { return std::fabs(a) < std::numeric_limits<double>::infinity(); }
  // A child location in the original path's expression, base + loading * (node
  // + 0.0), contracted exactly as the build contracts it (`fused` reports that).
  static SELNORM_TAIL_INLINE Value location(Value base, Value loading, Value node, bool) {
    return base + loading * (node + 0.0);
  }
  // One changed boundary of a telescoped batch in the expression form of
  // step_normalizer_batch_telescoping: the contribution step * tail added to
  // the normalizer and its magnitude to the magnitude. A build that contracts
  // the product into the normalizer sum does so here as there, and the
  // magnitude keeps the rounded product (star_normalizer_step_fused() reports
  // which form this build uses).
  static SELNORM_TAIL_INLINE void telescope(Value step, Value tail, Value &normalizer, Value &magnitude, bool) {
    const Value contribution = step * tail;
    normalizer += contribution;
    magnitude += std::fabs(contribution);
  }
  // The CDF table coefficients of cell `index`, by degree.
  static SELNORM_TAIL_INLINE void table(Value index, Value *coefficient) {
    const double *row = selnorm_cdf_table::coefficient[static_cast<int>(index)];
    for (int degree = 0; degree < 6; ++degree) coefficient[degree] = row[degree];
  }
  // Q(x) where the CDF table does not apply: the library erfc in this lane.
  static SELNORM_TAIL_INLINE Value ordinary_tail(Value oriented) {
    return 0.5 * std::erfc(oriented * inverse_sqrt_two);
  }
  // Q(x) of the telescoped step normalizers (selnorm_tail::upper_tail_affine).
  static SELNORM_TAIL_INLINE Value upper_tail(Value score) {
    return std::isnan(score) ? score : selnorm_tail::scalar_kernel::upper_tail(score);
  }
};

#if SELNORM_STAR_HAS_X86
// Four values in an AVX2 register; masks are all-ones lanes.
struct Avx2 {
  typedef __m256d Value;
  typedef __m256d Mask;
  static constexpr int width = 4;
  static constexpr int id = 1;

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
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value fused_score(Value a, Value b, Value c) {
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
    return selnorm_tail::star_avx2_kernel::gaussian_ordinate(t);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value negate(Value a) {
    return _mm256_xor_pd(a, _mm256_set1_pd(-0.0));
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value minimum(Value a, Value b) { return _mm256_min_pd(a, b); }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value maximum(Value a, Value b) { return _mm256_max_pd(a, b); }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value truncate(Value a) {
    return _mm256_round_pd(a, _MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value select(Mask m, Value a, Value b) {
    return _mm256_blendv_pd(b, a, m);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Mask finite(Value a) {
    return _mm256_cmp_pd(absolute(a), _mm256_set1_pd(std::numeric_limits<double>::infinity()), _CMP_LT_OQ);
  }
  // base + loading * (node + 0.0), fused exactly when the build fuses the
  // scalar expression (the barrier keeps this region from fusing it otherwise).
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value location(Value base, Value loading, Value node,
      bool fused_location) {
    const __m256d shifted = _mm256_add_pd(node, _mm256_setzero_pd());
    if (fused_location) return _mm256_fmadd_pd(loading, shifted, base);
    return _mm256_add_pd(base, separate(_mm256_mul_pd(loading, shifted)));
  }
  // The scalar lane's telescoped boundary in the form this build gives it:
  // the normalizer sum fused with the exact product when the build contracts
  // it, else the rounded product added; the magnitude always adds the rounded
  // product's absolute value.
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET void telescope(Value step, Value tail, Value &normalizer,
      Value &magnitude, bool fused_step) {
    const __m256d contribution = separate(_mm256_mul_pd(step, tail));
    normalizer = fused_step ? _mm256_fmadd_pd(step, tail, normalizer) : _mm256_add_pd(normalizer, contribution);
    magnitude = _mm256_add_pd(magnitude, absolute(contribution));
  }
  // The CDF table coefficients of each lane's cell, by degree: each cell's six
  // coefficients are loaded as one row and transposed (no gathers).
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET void table(Value index, Value *coefficient) {
    alignas(16) int cell[4];
    _mm_store_si128(reinterpret_cast<__m128i *>(cell), _mm256_cvttpd_epi32(index));
    const double *r0 = selnorm_cdf_table::coefficient[cell[0]], *r1 = selnorm_cdf_table::coefficient[cell[1]];
    const double *r2 = selnorm_cdf_table::coefficient[cell[2]], *r3 = selnorm_cdf_table::coefficient[cell[3]];
    const __m256d a0 = _mm256_loadu_pd(r0), a1 = _mm256_loadu_pd(r1);
    const __m256d a2 = _mm256_loadu_pd(r2), a3 = _mm256_loadu_pd(r3);
    const __m256d t0 = _mm256_unpacklo_pd(a0, a1), t1 = _mm256_unpackhi_pd(a0, a1);
    const __m256d t2 = _mm256_unpacklo_pd(a2, a3), t3 = _mm256_unpackhi_pd(a2, a3);
    coefficient[0] = _mm256_permute2f128_pd(t0, t2, 0x20);
    coefficient[1] = _mm256_permute2f128_pd(t1, t3, 0x20);
    coefficient[2] = _mm256_permute2f128_pd(t0, t2, 0x31);
    coefficient[3] = _mm256_permute2f128_pd(t1, t3, 0x31);
    const __m256d u0 = _mm256_set_m128d(_mm_loadu_pd(r2 + 4), _mm_loadu_pd(r0 + 4));
    const __m256d u1 = _mm256_set_m128d(_mm_loadu_pd(r3 + 4), _mm_loadu_pd(r1 + 4));
    coefficient[4] = _mm256_unpacklo_pd(u0, u1);
    coefficient[5] = _mm256_unpackhi_pd(u0, u1);
  }
  // Q(x) where the CDF table does not apply: the package's rational tail.
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value ordinary_tail(Value oriented) {
    return selnorm_tail::star_avx2_kernel::upper_tail(oriented);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX2_TARGET Value upper_tail(Value score) {
    return selnorm_tail::star_avx2_kernel::upper_tail(score);
  }
};
#endif

#if SELNORM_STAR_HAS_AVX512
// Eight values in an AVX-512 register; masks are mask registers.
struct Avx512 {
  typedef __m512d Value;
  typedef __mmask8 Mask;
  static constexpr int width = 8;
  static constexpr int id = 2;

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
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value fused_score(Value a, Value b, Value c) {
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
    return selnorm_tail::star_avx512_kernel::gaussian_ordinate(t);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value negate(Value a) {
    return _mm512_xor_pd(a, _mm512_set1_pd(-0.0));
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value minimum(Value a, Value b) { return _mm512_min_pd(a, b); }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value maximum(Value a, Value b) { return _mm512_max_pd(a, b); }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value truncate(Value a) {
    return _mm512_roundscale_pd(a, _MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value select(Mask m, Value a, Value b) {
    return _mm512_mask_blend_pd(m, b, a);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Mask finite(Value a) {
    return _mm512_cmp_pd_mask(_mm512_abs_pd(a), _mm512_set1_pd(std::numeric_limits<double>::infinity()),
      _CMP_LT_OQ);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value location(Value base, Value loading, Value node,
      bool fused_location) {
    const __m512d shifted = _mm512_add_pd(node, _mm512_setzero_pd());
    if (fused_location) return _mm512_fmadd_pd(loading, shifted, base);
    return _mm512_add_pd(base, separate(_mm512_mul_pd(loading, shifted)));
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET void telescope(Value step, Value tail, Value &normalizer,
      Value &magnitude, bool fused_step) {
    const __m512d contribution = separate(_mm512_mul_pd(step, tail));
    normalizer = fused_step ? _mm512_fmadd_pd(step, tail, normalizer) : _mm512_add_pd(normalizer, contribution);
    magnitude = _mm512_add_pd(magnitude, absolute(contribution));
  }
  // As in the AVX2 lane, for each half of the eight cells.
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET void table(Value index, Value *coefficient) {
    alignas(32) int cell[8];
    _mm256_store_si256(reinterpret_cast<__m256i *>(cell), _mm512_cvttpd_epi32(index));
    __m256d half[2][6];
    for (int h = 0; h < 2; ++h) {
      const double *r0 = selnorm_cdf_table::coefficient[cell[4 * h]];
      const double *r1 = selnorm_cdf_table::coefficient[cell[4 * h + 1]];
      const double *r2 = selnorm_cdf_table::coefficient[cell[4 * h + 2]];
      const double *r3 = selnorm_cdf_table::coefficient[cell[4 * h + 3]];
      const __m256d a0 = _mm256_loadu_pd(r0), a1 = _mm256_loadu_pd(r1);
      const __m256d a2 = _mm256_loadu_pd(r2), a3 = _mm256_loadu_pd(r3);
      const __m256d t0 = _mm256_unpacklo_pd(a0, a1), t1 = _mm256_unpackhi_pd(a0, a1);
      const __m256d t2 = _mm256_unpacklo_pd(a2, a3), t3 = _mm256_unpackhi_pd(a2, a3);
      half[h][0] = _mm256_permute2f128_pd(t0, t2, 0x20);
      half[h][1] = _mm256_permute2f128_pd(t1, t3, 0x20);
      half[h][2] = _mm256_permute2f128_pd(t0, t2, 0x31);
      half[h][3] = _mm256_permute2f128_pd(t1, t3, 0x31);
      const __m256d u0 = _mm256_set_m128d(_mm_loadu_pd(r2 + 4), _mm_loadu_pd(r0 + 4));
      const __m256d u1 = _mm256_set_m128d(_mm_loadu_pd(r3 + 4), _mm_loadu_pd(r1 + 4));
      half[h][4] = _mm256_unpacklo_pd(u0, u1);
      half[h][5] = _mm256_unpackhi_pd(u0, u1);
    }
    for (int degree = 0; degree < 6; ++degree) {
      coefficient[degree] = _mm512_insertf64x4(_mm512_castpd256_pd512(half[0][degree]), half[1][degree], 1);
    }
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value ordinary_tail(Value oriented) {
    return selnorm_tail::star_avx512_kernel::upper_tail(oriented);
  }
  static SELNORM_TAIL_INLINE SELNORM_STAR_AVX512_TARGET Value upper_tail(Value score) {
    return selnorm_tail::star_avx512_kernel::upper_tail(score);
  }
};
#endif

#if SELNORM_STAR_HAS_NEON
// Two values in an Advanced SIMD register, operation for operation the AVX2
// lane; masks are all-ones lanes.
struct Neon {
  typedef float64x2_t Value;
  typedef uint64x2_t Mask;
  static constexpr int width = 2;
  static constexpr int id = 3;

  static SELNORM_TAIL_INLINE Value zero() { return vdupq_n_f64(0.0); }
  static SELNORM_TAIL_INLINE Value splat(double value) { return vdupq_n_f64(value); }
  // Lane indices (0, 1) below `lanes`.
  static SELNORM_TAIL_INLINE Mask first(int lanes) {
    return vcltq_f64(vsetq_lane_f64(1.0, vdupq_n_f64(0.0), 1), vdupq_n_f64(static_cast<double>(lanes)));
  }
  static SELNORM_TAIL_INLINE Value load(const double *p) { return vld1q_f64(p); }
  // The first `lanes` values, `fill` elsewhere; no memory past them is read.
  static SELNORM_TAIL_INLINE Value load_partial(const double *p, int lanes, double fill) {
    if (lanes >= 2) return vld1q_f64(p);
    const float64x2_t filled = vdupq_n_f64(fill);
    return lanes > 0 ? vld1q_lane_f64(p, filled, 0) : filled;
  }
  static SELNORM_TAIL_INLINE void store(double *p, Value v) { vst1q_f64(p, v); }
  static SELNORM_TAIL_INLINE void store_partial(double *p, int lanes, Value v) {
    if (lanes >= 2) {
      vst1q_f64(p, v);
    } else if (lanes > 0) {
      vst1q_lane_f64(p, v, 0);
    }
  }
  static SELNORM_TAIL_INLINE Value add(Value a, Value b) { return vaddq_f64(a, b); }
  static SELNORM_TAIL_INLINE Value subtract(Value a, Value b) { return vsubq_f64(a, b); }
  static SELNORM_TAIL_INLINE Value multiply(Value a, Value b) { return vmulq_f64(a, b); }
  static SELNORM_TAIL_INLINE Value divide(Value a, Value b) { return vdivq_f64(a, b); }
  // a * b + c in one rounding: FMLA computes c + a * b.
  static SELNORM_TAIL_INLINE Value fused(Value a, Value b, Value c) { return vfmaq_f64(c, a, b); }
  static SELNORM_TAIL_INLINE Value fused_score(Value a, Value b, Value c) { return vfmaq_f64(c, a, b); }
  static SELNORM_TAIL_INLINE Value absolute(Value a) { return vabsq_f64(a); }
  static SELNORM_TAIL_INLINE Value separate(Value a) {
    __asm__("" : "+w"(a));
    return a;
  }
  static SELNORM_TAIL_INLINE Mask less(Value a, Value b) { return vcltq_f64(a, b); }
  static SELNORM_TAIL_INLINE Mask less_equal(Value a, Value b) { return vcleq_f64(a, b); }
  static SELNORM_TAIL_INLINE Mask greater(Value a, Value b) { return vcgtq_f64(a, b); }
  static SELNORM_TAIL_INLINE Mask greater_equal(Value a, Value b) { return vcgeq_f64(a, b); }
  static SELNORM_TAIL_INLINE Mask equal(Value a, Value b) { return vceqq_f64(a, b); }
  static SELNORM_TAIL_INLINE Mask both(Mask a, Mask b) { return vandq_u64(a, b); }
  static SELNORM_TAIL_INLINE Mask either(Mask a, Mask b) { return vorrq_u64(a, b); }
  // b and not a (BIC computes its first operand and not its second).
  static SELNORM_TAIL_INLINE Mask but_not(Mask a, Mask b) { return vbicq_u64(b, a); }
  static SELNORM_TAIL_INLINE Mask constant(bool value) { return vdupq_n_u64(value ? ~UINT64_C(0) : 0); }
  static SELNORM_TAIL_INLINE bool any(Mask m) { return (vgetq_lane_u64(m, 0) | vgetq_lane_u64(m, 1)) != 0; }
  // The lanes' top bits, as MOVMSKPD gives them.
  static SELNORM_TAIL_INLINE unsigned bits(Mask m) {
    return static_cast<unsigned>((vgetq_lane_u64(m, 0) >> 63) | ((vgetq_lane_u64(m, 1) >> 63) << 1));
  }
  static SELNORM_TAIL_INLINE void accumulate(double *p, int lanes, Mask m, Value v) {
    if (lanes >= 2) {
      const float64x2_t old = vld1q_f64(p);
      vst1q_f64(p, vbslq_f64(m, vaddq_f64(old, v), old));
    } else if (vgetq_lane_u64(m, 0) != 0) {
      vst1q_lane_f64(p, vaddq_f64(vld1q_lane_f64(p, vdupq_n_f64(0.0), 0), v), 0);
    }
  }
  static SELNORM_TAIL_INLINE Value gaussian_ordinate(Value t) {
    return selnorm_tail::star_neon_kernel::gaussian_ordinate(t);
  }
  // FNEG flips the sign bit only, as the AVX2 lane's XOR with -0.0.
  static SELNORM_TAIL_INLINE Value negate(Value a) { return vnegq_f64(a); }
  // MINPD and MAXPD: the second operand unless the first compares below/above
  // (not FMIN/FMAX, which differ for NaN and for zeros of either sign).
  static SELNORM_TAIL_INLINE Value minimum(Value a, Value b) { return vbslq_f64(vcltq_f64(a, b), a, b); }
  static SELNORM_TAIL_INLINE Value maximum(Value a, Value b) { return vbslq_f64(vcgtq_f64(a, b), a, b); }
  // Toward zero (FRINTZ).
  static SELNORM_TAIL_INLINE Value truncate(Value a) { return vrndq_f64(a); }
  static SELNORM_TAIL_INLINE Value select(Mask m, Value a, Value b) { return vbslq_f64(m, a, b); }
  static SELNORM_TAIL_INLINE Mask finite(Value a) {
    return vcltq_f64(vabsq_f64(a), vdupq_n_f64(std::numeric_limits<double>::infinity()));
  }
  static SELNORM_TAIL_INLINE Value location(Value base, Value loading, Value node, bool fused_location) {
    const float64x2_t shifted = vaddq_f64(node, vdupq_n_f64(0.0));
    if (fused_location) return vfmaq_f64(base, loading, shifted);
    return vaddq_f64(base, separate(vmulq_f64(loading, shifted)));
  }
  static SELNORM_TAIL_INLINE void telescope(Value step, Value tail, Value &normalizer, Value &magnitude,
      bool fused_step) {
    const float64x2_t contribution = separate(vmulq_f64(step, tail));
    normalizer = fused_step ? vfmaq_f64(normalizer, step, tail) : vaddq_f64(normalizer, contribution);
    magnitude = vaddq_f64(magnitude, vabsq_f64(contribution));
  }
  // The CDF table coefficients of each lane's cell, by degree: the two cells'
  // rows loaded two coefficients at a time and transposed (no gathers).
  static SELNORM_TAIL_INLINE void table(Value index, Value *coefficient) {
    const int64x2_t cell = vcvtq_s64_f64(index);
    const double *r0 = selnorm_cdf_table::coefficient[vgetq_lane_s64(cell, 0)];
    const double *r1 = selnorm_cdf_table::coefficient[vgetq_lane_s64(cell, 1)];
    for (int degree = 0; degree < 6; degree += 2) {
      const float64x2_t a = vld1q_f64(r0 + degree), b = vld1q_f64(r1 + degree);
      coefficient[degree] = vzip1q_f64(a, b);
      coefficient[degree + 1] = vzip2q_f64(a, b);
    }
  }
  static SELNORM_TAIL_INLINE Value ordinary_tail(Value oriented) {
    return selnorm_tail::star_neon_kernel::upper_tail(oriented);
  }
  static SELNORM_TAIL_INLINE Value upper_tail(Value score) {
    return selnorm_tail::star_neon_kernel::upper_tail(score);
  }
};
#endif

}  // namespace selnorm_star_lanes

#endif
