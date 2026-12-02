#ifndef ROBMA_SELNORM_TAIL_H_
#define ROBMA_SELNORM_TAIL_H_

#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>

#if defined(__GNUC__)
#define SELNORM_TAIL_INLINE inline __attribute__((always_inline))
#else
#define SELNORM_TAIL_INLINE inline
#endif

// The AVX2 lane needs a per-function target region, which is spelled
// "#pragma GCC target" and is not accepted by clang or MSVC. Those compilers
// use the scalar lane below, which is itself faster than the library erfc it
// replaces, so this is a missing speedup rather than a missing capability.
#if defined(__GNUC__) && !defined(__clang__) &&     (defined(__x86_64__) || defined(_M_X64))
#define SELNORM_TAIL_HAS_AVX2 1
#include <immintrin.h>
#else
#define SELNORM_TAIL_HAS_AVX2 0
#endif

// The zplot star lanes (selnorm-star-lanes.h) use per-function target
// attributes only, which GCC and clang (which also defines __GNUC__) both
// accept: their x86-64 lanes (AVX2, AVX-512, chosen at run time) exist for
// either compiler on x86-64, their NEON lane for either on AArch64 when the
// target has Advanced SIMD (__ARM_NEON: part of the base architecture, so
// every target unless a build disables it). Other compilers, architectures and
// targets keep the scalar star lane.
#if defined(__GNUC__) && (defined(__x86_64__) || defined(_M_X64))
#define SELNORM_STAR_HAS_X86 1
#else
#define SELNORM_STAR_HAS_X86 0
#endif
// The AVX-512 star lane, its tail-kernel copy and its register barrier are
// compiled by GCC only: clang 19.1.7 rejected the 512-bit intrinsics and the
// "+v" barrier on baseline x86-64 targets without the evex512 target feature
// (which earlier clang versions do not know), while a clang 21.1.8 build
// accepted them; the rule does not follow clang versions. Under clang on
// x86-64 the star path has the scalar and AVX2 lanes.
#if SELNORM_STAR_HAS_X86 && !defined(__clang__)
#define SELNORM_STAR_HAS_AVX512 1
#else
#define SELNORM_STAR_HAS_AVX512 0
#endif
#if defined(__GNUC__) && defined(__aarch64__) && defined(__ARM_NEON)
#define SELNORM_STAR_HAS_NEON 1
#else
#define SELNORM_STAR_HAS_NEON 0
#endif

// Batched standard-normal upper-tail probabilities for the selection kernels.
//
// Every step-weight normalizer is a weighted sum of Q(x) = P(Z > x) at scores
// that share one row's scale and differ only in the quadrature location, so the
// kernels evaluate the same special function at thousands of arguments per
// state. The library's scalar erfc costs about 26 ns per argument on the
// reference build and blocks vectorization.
//
// Q is evaluated on the three argument ranges the established algorithms use
// (Cody 1969, Math. Comp. 23:631-637, which is what R's own pnorm evaluates),
// with the rational coefficients fitted against an arbitrary-precision
// reference rather than taken on trust, and with exp in the Cephes rational
// form. The fitted relative errors are below 1e-18, so double rounding
// dominates; the package tests assert agreement with pnorm and erfc over a
// dense argument grid, where this is in fact closer to the exact tail than the
// library erfc is beyond about eight standard deviations.
//
// The scalar and AVX2 lanes share the region boundaries and rational kernels.
// The vector lane uses hardware FMA to compensate the Gaussian square with one
// exponential; the scalar lane keeps Cody's split to avoid software FMA cost.
// Fused polynomial operations also round differently between lanes. The
// package tests assert their relative agreement to 1e-14.

namespace selnorm_tail {

// Phi(x) - 1/2 = x * R(x^2) for |x| <= 0.67448975; fitted relative error
// 1.5e-20.
const int central_degree = 4;
const double central_numerator[5] = {
  0.398942280401432677934, 0.023391444506584200868,
  0.00353529226284461142329, 0.0000486115922823997155555,
  0.00000144459843283355322552
};
const double central_denominator[4] = {
  0.225300322851332611792, 0.0214117173536862530242,
  0.00103415315553786721669, 0.0000218718200710845228644
};

// Q(y) = exp(-y^2/2) * R(y) for 0.67448975 < y <= sqrt(32); fitted relative
// error 2.9e-19.
const int middle_degree = 9;
const double middle_numerator[10] = {
  0.500000000000625392183, 0.658631771741979888792,
  0.433659208656499318894, 0.179467115325292050143,
  0.0503838135867302869886, 0.00977104553999546513378,
  0.00127814411532389928245, 0.000103580633827034798779,
  0.00000402559766620178586876, -6.28615672558255165791e-15
};
const double middle_denominator[9] = {
  2.11514810430173107977, 2.05496243346281075071,
  1.20694449775612617988, 0.473836795601048224271,
  0.129476631128674834062, 0.0247520502090748082336,
  0.00321392120728809578456, 0.00025963820507150268528,
  0.000010090675539696163043
};

// Q(y) = exp(-y^2/2) * (c - s R(s)) / y with s = 1/y^2, for sqrt(32) < y <=
// 37.5193; fitted relative error 9.7e-19.
const int far_degree = 6;
const double far_numerator[7] = {
  0.398942280401432666664, 26.6366087969648946742,
  619.64764135519764592, 6116.80669705551546094,
  24657.9433372222621096, 30916.7349136973747696,
  2333.97848345269519012
};
const double far_denominator[6] = {
  69.7680767507569633463, 1747.53052838170591458,
  19633.6310511264946558, 100876.881266441649314,
  213577.809126302834304, 133650.291594108042916
};

const double small_cut  = 0.67448975;
const double middle_cut = 5.656854249492380195206754896838;   // sqrt(32)
const double tail_cut   = 37.5193;
const double inverse_root_two_pi = 0.398942280401432677939946059934;

// Cephes exp coefficients. The arguments these tails need lie in [-710, 0].
const double exp_log2e    = 1.4426950408889634073599246810019;
const double exp_ln2_high = 6.93145751953125e-1;
const double exp_ln2_low  = 1.42860682030941723212e-6;
const double exp_p[3] = {
  1.26177193074810590878e-4, 3.02994407707441961300e-2,
  9.99999999999999999910e-1
};
const double exp_q[4] = {
  3.00198505138664455042e-6, 2.52448340349684104192e-3,
  2.27265548208155028766e-1, 2.0
};


// -------------------------------------------------------------------------- //
// Scalar lane. Every primitive is inlined: a lane operation left as a call
// taking or returning a 256-bit vector is not callable from generic code.
// -------------------------------------------------------------------------- //
struct ScalarLane {
  typedef double Value;
  typedef bool Mask;
  static constexpr bool compensated_ordinate = false;

  static SELNORM_TAIL_INLINE Value splat(double value) { return value; }
  static SELNORM_TAIL_INLINE Value add(Value a, Value b) { return a + b; }
  static SELNORM_TAIL_INLINE Value subtract(Value a, Value b) { return a - b; }
  static SELNORM_TAIL_INLINE Value multiply(Value a, Value b) { return a * b; }
  static SELNORM_TAIL_INLINE Value divide(Value a, Value b) { return a / b; }
  // Written as a product and a sum rather than std::fma: without a hardware
  // fused multiply-add enabled at compile time the library call is software
  // emulation, which costs more than the whole approximation. A build that
  // does enable one contracts this back into a single instruction. The
  // approximations carry relative errors below 1e-18, so the extra rounding
  // per step stays far inside the double-precision result.
  static SELNORM_TAIL_INLINE Value fused(Value a, Value b, Value c) {
    return a * b + c;
  }
  static SELNORM_TAIL_INLINE Value absolute(Value a) { return std::fabs(a); }

  // Round to nearest, ties to even, for |a| below 2^51. Adding and removing
  // 1.5 * 2^52 does that with two additions; std::nearbyint has to consult the
  // rounding mode and is a library call here.
  static SELNORM_TAIL_INLINE Value round_nearest(Value a) {
    const double shift = 6755399441055744.0;   // 2^52 + 2^51
    return (a + shift) - shift;
  }

  // 2^exponent for an integral exponent in [-1022, 1023].
  static SELNORM_TAIL_INLINE Value power_of_two(Value exponent) {
    const std::int64_t bits =
      (static_cast<std::int64_t>(exponent) + 1023) << 52;
    double value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
  }

  // Truncation to a multiple of one sixteenth. Such a value and its square are
  // exact in binary, which is what keeps exp(-x^2/2) accurate at large x.
  // Truncation toward zero; the argument is a magnitude below 38, so the
  // integer conversion is exact and matches the vector lane's rounding mode.
  static SELNORM_TAIL_INLINE Value sixteenth(Value a) {
    return static_cast<double>(static_cast<int>(a * 16.0)) * 0.0625;
  }

  static SELNORM_TAIL_INLINE Mask less_equal(Value a, Value b) {
    return a <= b;
  }
  static SELNORM_TAIL_INLINE Mask greater(Value a, Value b) { return a > b; }
  static SELNORM_TAIL_INLINE Value select(Mask mask, Value when_true,
                                          Value when_false) {
    return mask ? when_true : when_false;
  }
  static SELNORM_TAIL_INLINE bool any(Mask mask) { return mask; }
  static SELNORM_TAIL_INLINE Mask negate(Mask mask) { return !mask; }
  static SELNORM_TAIL_INLINE Mask conjunction(Mask left, Mask right) {
    return left && right;
  }
};

// This header's kernel copies need no target attribute: the scalar one runs
// on the default target, the vector ones sit inside GCC target regions.
namespace scalar_kernel {
#define SELNORM_TAIL_LANE ScalarLane
#define SELNORM_TAIL_TARGET
#include "selnorm-tail-kernel.cc.inc"
#undef SELNORM_TAIL_TARGET
#undef SELNORM_TAIL_LANE
}


// -------------------------------------------------------------------------- //
// AVX2 lane, defined inside the target region together with its own copy of
// the kernel so that every intrinsic inlines there.
// -------------------------------------------------------------------------- //
#if SELNORM_TAIL_HAS_AVX2
#pragma GCC push_options
#pragma GCC target("avx2,fma")

struct VectorLane {
  typedef __m256d Value;
  typedef __m256d Mask;
  static constexpr bool compensated_ordinate = true;

  static SELNORM_TAIL_INLINE Value splat(double value) {
    return _mm256_set1_pd(value);
  }
  static SELNORM_TAIL_INLINE Value add(Value a, Value b) {
    return _mm256_add_pd(a, b);
  }
  static SELNORM_TAIL_INLINE Value subtract(Value a, Value b) {
    return _mm256_sub_pd(a, b);
  }
  static SELNORM_TAIL_INLINE Value multiply(Value a, Value b) {
    return _mm256_mul_pd(a, b);
  }
  static SELNORM_TAIL_INLINE Value divide(Value a, Value b) {
    return _mm256_div_pd(a, b);
  }
  static SELNORM_TAIL_INLINE Value fused(Value a, Value b, Value c) {
    return _mm256_fmadd_pd(a, b, c);
  }
  static SELNORM_TAIL_INLINE Value absolute(Value a) {
    return _mm256_andnot_pd(_mm256_set1_pd(-0.0), a);
  }
  static SELNORM_TAIL_INLINE Value round_nearest(Value a) {
    return _mm256_round_pd(a, _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
  }
  static SELNORM_TAIL_INLINE Value power_of_two(Value exponent) {
    const __m256i wide = _mm256_cvtepi32_epi64(_mm256_cvtpd_epi32(exponent));
    return _mm256_castsi256_pd(_mm256_slli_epi64(
      _mm256_add_epi64(wide, _mm256_set1_epi64x(1023)), 52));
  }
  static SELNORM_TAIL_INLINE Value sixteenth(Value a) {
    return _mm256_mul_pd(
      _mm256_round_pd(_mm256_mul_pd(a, _mm256_set1_pd(16.0)),
                      _MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC),
      _mm256_set1_pd(0.0625));
  }
  static SELNORM_TAIL_INLINE Mask less_equal(Value a, Value b) {
    return _mm256_cmp_pd(a, b, _CMP_LE_OQ);
  }
  static SELNORM_TAIL_INLINE Mask greater(Value a, Value b) {
    return _mm256_cmp_pd(a, b, _CMP_GT_OQ);
  }
  static SELNORM_TAIL_INLINE Value select(Mask mask, Value when_true,
                                          Value when_false) {
    return _mm256_blendv_pd(when_false, when_true, mask);
  }
  static SELNORM_TAIL_INLINE bool any(Mask mask) {
    return _mm256_movemask_pd(mask) != 0;
  }
  static SELNORM_TAIL_INLINE Mask negate(Mask mask) {
    return _mm256_xor_pd(mask, _mm256_castsi256_pd(_mm256_set1_epi64x(-1)));
  }
  static SELNORM_TAIL_INLINE Mask conjunction(Mask left, Mask right) {
    return _mm256_and_pd(left, right);
  }
};

namespace vector_kernel {
#define SELNORM_TAIL_LANE VectorLane
#define SELNORM_TAIL_TARGET
#include "selnorm-tail-kernel.cc.inc"
#undef SELNORM_TAIL_TARGET
#undef SELNORM_TAIL_LANE
}


// out[i] = Q(offset - mean[i] * inverse_sd), four arguments at a time. The
// remainder goes through the same lane on a padded vector, so a value's tail
// does not depend on where the batch boundary happens to fall.
inline void upper_tail_affine_avx2(const double *mean, std::size_t count,
                                   double offset, double inverse_sd,
                                   double *out)
{
  const __m256d intercept = _mm256_set1_pd(offset);
  const __m256d slope = _mm256_set1_pd(-inverse_sd);
  std::size_t index = 0;
  for (; index + 4 <= count; index += 4) {
    const __m256d score = _mm256_fmadd_pd(
      _mm256_loadu_pd(mean + index), slope, intercept);
    _mm256_storeu_pd(out + index, vector_kernel::upper_tail(score));
  }
  if (index < count) {
    double padded_in[4] = {0.0, 0.0, 0.0, 0.0};
    double padded_out[4];
    const std::size_t remainder = count - index;
    for (std::size_t lane = 0; lane < remainder; ++lane) {
      padded_in[lane] = mean[index + lane];
    }
    const __m256d score = _mm256_fmadd_pd(
      _mm256_loadu_pd(padded_in), slope, intercept);
    _mm256_storeu_pd(padded_out, vector_kernel::upper_tail(score));
    for (std::size_t lane = 0; lane < remainder; ++lane) {
      out[index + lane] = padded_out[lane];
    }
  }
}

// One changed boundary: evaluate and validate the row in one pass. Products
// remain untouched until the caller has validated every block of the row.
inline bool single_boundary_normalizers_avx2(
  const double *location, std::size_t count, double offset, double inverse_sd,
  double last, double step, double *value)
{
  const __m256d intercept = _mm256_set1_pd(offset);
  const __m256d slope = _mm256_set1_pd(-inverse_sd);
  const __m256d scale = _mm256_set1_pd(step);
  const __m256d base = _mm256_set1_pd(last);
  const __m256d absolute_base = _mm256_set1_pd(std::fabs(last));
  const __m256d sign = _mm256_set1_pd(-0.0);
  const __m256d maximum = _mm256_set1_pd(std::numeric_limits<double>::max());
  const __m256d minimum = _mm256_set1_pd(std::numeric_limits<double>::min());
  const __m256d ratio = _mm256_set1_pd(1e-8);
  __m256d valid = _mm256_castsi256_pd(_mm256_set1_epi64x(-1));
  std::size_t index = 0;
  for (; index + 4 <= count; index += 4) {
    const __m256d mean = _mm256_loadu_pd(location + index);
    const __m256d score = _mm256_fmadd_pd(mean, slope, intercept);
    const __m256d contribution = _mm256_mul_pd(scale, vector_kernel::upper_tail(score));
    const __m256d normalizer = _mm256_add_pd(base, contribution);
    const __m256d magnitude = _mm256_add_pd(absolute_base,
      _mm256_andnot_pd(sign, contribution));
    _mm256_storeu_pd(value + index, normalizer);
    __m256d ok = _mm256_cmp_pd(_mm256_andnot_pd(sign, mean), maximum, _CMP_LE_OQ);
    ok = _mm256_and_pd(ok, _mm256_cmp_pd(normalizer, maximum, _CMP_LE_OQ));
    ok = _mm256_and_pd(ok, _mm256_cmp_pd(normalizer, minimum, _CMP_GT_OQ));
    ok = _mm256_and_pd(ok, _mm256_cmp_pd(normalizer,
      _mm256_mul_pd(ratio, magnitude), _CMP_GT_OQ));
    valid = _mm256_and_pd(valid, ok);
  }
  bool all = _mm256_movemask_pd(valid) == 15;
  if (index < count) {
    // Keep the existing padded tail evaluation and scalar remainder arithmetic.
    double tail[4];
    upper_tail_affine_avx2(location + index, count - index, offset, inverse_sd, tail);
    for (std::size_t lane = 0; index < count; ++index, ++lane) {
      const double contribution = step * tail[lane];
      value[index] = last;
      value[index] += contribution;
      double magnitude = std::fabs(last);
      magnitude += std::fabs(contribution);
      all &= (std::fabs(location[index]) <= std::numeric_limits<double>::max()) &
             (value[index] <= std::numeric_limits<double>::max()) &
             (value[index] > std::numeric_limits<double>::min()) &
             (value[index] > 1e-8 * magnitude);
    }
  }
  return all;
}

// Elementwise helpers of the double-precision step normalizer products
// (SelNormDoubleProducts in selnorm.h), vectorized like the tail itself. The
// scalar versions after the region compute the same expressions.
//
// value[i] += step * tail[i] and magnitude[i] += |step * tail[i]|.
inline void accumulate_boundary_avx2(const double *tail, std::size_t count,
                                     double step, double *value,
                                     double *magnitude)
{
  const __m256d scale = _mm256_set1_pd(step);
  const __m256d sign = _mm256_set1_pd(-0.0);
  std::size_t index = 0;
  for (; index + 4 <= count; index += 4) {
    const __m256d contribution = _mm256_mul_pd(scale, _mm256_loadu_pd(tail + index));
    _mm256_storeu_pd(value + index,
      _mm256_add_pd(_mm256_loadu_pd(value + index), contribution));
    _mm256_storeu_pd(magnitude + index,
      _mm256_add_pd(_mm256_loadu_pd(magnitude + index),
                    _mm256_andnot_pd(sign, contribution)));
  }
  for (; index < count; ++index) {
    const double contribution = step * tail[index];
    value[index] += contribution;
    magnitude[index] += std::fabs(contribution);
  }
}

// Whether every location is finite and every value passes the checks of the
// batch step normalizer (finite, above the smallest normal, above 1e-8 of its
// magnitude).
inline bool validate_normalizers_avx2(const double *location, const double *value,
                                      const double *magnitude, std::size_t count)
{
  const __m256d sign = _mm256_set1_pd(-0.0);
  const __m256d maximum = _mm256_set1_pd(std::numeric_limits<double>::max());
  const __m256d minimum = _mm256_set1_pd(std::numeric_limits<double>::min());
  const __m256d ratio = _mm256_set1_pd(1e-8);
  __m256d valid = _mm256_castsi256_pd(_mm256_set1_epi64x(-1));
  std::size_t index = 0;
  for (; index + 4 <= count; index += 4) {
    const __m256d normalizer = _mm256_loadu_pd(value + index);
    __m256d ok = _mm256_cmp_pd(
      _mm256_andnot_pd(sign, _mm256_loadu_pd(location + index)), maximum, _CMP_LE_OQ);
    ok = _mm256_and_pd(ok, _mm256_cmp_pd(normalizer, maximum, _CMP_LE_OQ));
    ok = _mm256_and_pd(ok, _mm256_cmp_pd(normalizer, minimum, _CMP_GT_OQ));
    ok = _mm256_and_pd(ok, _mm256_cmp_pd(normalizer,
      _mm256_mul_pd(ratio, _mm256_loadu_pd(magnitude + index)), _CMP_GT_OQ));
    valid = _mm256_and_pd(valid, ok);
  }
  bool all = _mm256_movemask_pd(valid) == 15;
  for (; index < count; ++index) {
    all &= (std::fabs(location[index]) <= std::numeric_limits<double>::max()) &
           (value[index] <= std::numeric_limits<double>::max()) &
           (value[index] > std::numeric_limits<double>::min()) &
           (value[index] > 1e-8 * magnitude[index]);
  }
  return all;
}

// product[i] *= value[i], and whether every updated product lies in
// [2^-960, 2^960].
inline bool multiply_products_avx2(const double *value, std::size_t count, double *product)
{
  const __m256d lowest = _mm256_set1_pd(0x1p-960);
  const __m256d highest = _mm256_set1_pd(0x1p960);
  __m256d valid = _mm256_castsi256_pd(_mm256_set1_epi64x(-1));
  std::size_t index = 0;
  for (; index + 4 <= count; index += 4) {
    const __m256d updated = _mm256_mul_pd(_mm256_loadu_pd(product + index),
                                          _mm256_loadu_pd(value + index));
    _mm256_storeu_pd(product + index, updated);
    valid = _mm256_and_pd(valid, _mm256_and_pd(
      _mm256_cmp_pd(updated, lowest, _CMP_GE_OQ), _mm256_cmp_pd(updated, highest, _CMP_LE_OQ)));
  }
  bool all = _mm256_movemask_pd(valid) == 15;
  for (; index < count; ++index) {
    const double updated = product[index] * value[index];
    product[index] = updated;
    all &= (updated >= 0x1p-960) & (updated <= 0x1p960);
  }
  return all;
}

#pragma GCC pop_options


inline bool avx2_available()
{
  static const bool supported = __builtin_cpu_supports("avx2") &&
    __builtin_cpu_supports("fma");
  return supported;
}
#endif


// Eight-wide evaluation of the same kernel on CPUs and operating systems that
// support the AVX-512 state. Keep this target region separate from AVX2 and
// dispatch at runtime; small batches and other CPUs retain the existing lanes.
#if SELNORM_TAIL_HAS_AVX2
#pragma GCC push_options
#pragma GCC target("avx512f,avx512dq,fma")
struct WideLane {
  typedef __m512d Value;
  typedef __mmask8 Mask;
  static constexpr bool compensated_ordinate = true;

  static SELNORM_TAIL_INLINE Value splat(double value) {
    return _mm512_set1_pd(value);
  }
  static SELNORM_TAIL_INLINE Value add(Value a, Value b) {
    return _mm512_add_pd(a, b);
  }
  static SELNORM_TAIL_INLINE Value subtract(Value a, Value b) {
    return _mm512_sub_pd(a, b);
  }
  static SELNORM_TAIL_INLINE Value multiply(Value a, Value b) {
    return _mm512_mul_pd(a, b);
  }
  static SELNORM_TAIL_INLINE Value divide(Value a, Value b) {
    return _mm512_div_pd(a, b);
  }
  static SELNORM_TAIL_INLINE Value fused(Value a, Value b, Value c) {
    return _mm512_fmadd_pd(a, b, c);
  }
  static SELNORM_TAIL_INLINE Value absolute(Value a) {
    return _mm512_andnot_pd(_mm512_set1_pd(-0.0), a);
  }
  static SELNORM_TAIL_INLINE Value round_nearest(Value a) {
    return _mm512_roundscale_pd(a, _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
  }
  static SELNORM_TAIL_INLINE Value power_of_two(Value exponent) {
    const __m512i wide = _mm512_cvtpd_epi64(exponent);
    return _mm512_castsi512_pd(_mm512_slli_epi64(
      _mm512_add_epi64(wide, _mm512_set1_epi64(1023)), 52));
  }
  static SELNORM_TAIL_INLINE Value sixteenth(Value a) {
    return _mm512_mul_pd(
      _mm512_roundscale_pd(_mm512_mul_pd(a, _mm512_set1_pd(16.0)),
                      _MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC),
      _mm512_set1_pd(0.0625));
  }
  static SELNORM_TAIL_INLINE Mask less_equal(Value a, Value b) {
    return _mm512_cmp_pd_mask(a, b, _CMP_LE_OQ);
  }
  static SELNORM_TAIL_INLINE Mask greater(Value a, Value b) {
    return _mm512_cmp_pd_mask(a, b, _CMP_GT_OQ);
  }
  static SELNORM_TAIL_INLINE Value select(Mask mask, Value when_true,
                                          Value when_false) {
    return _mm512_mask_blend_pd(mask, when_false, when_true);
  }
  static SELNORM_TAIL_INLINE bool any(Mask mask) {
    return mask != 0;
  }
  static SELNORM_TAIL_INLINE Mask negate(Mask mask) {
    return static_cast<Mask>(~mask);
  }
  static SELNORM_TAIL_INLINE Mask conjunction(Mask left, Mask right) {
    return left & right;
  }
};


namespace wide_kernel {
#define SELNORM_TAIL_LANE WideLane
#define SELNORM_TAIL_TARGET
#include "selnorm-tail-kernel.cc.inc"
#undef SELNORM_TAIL_TARGET
#undef SELNORM_TAIL_LANE
}
inline void upper_tail_affine_avx512(const double *mean, std::size_t count,
                                   double offset, double inverse_sd,
                                   double *out)
{
  const __m512d intercept = _mm512_set1_pd(offset);
  const __m512d slope = _mm512_set1_pd(-inverse_sd);
  std::size_t index = 0;
  for (; index + 8 <= count; index += 8) {
    const __m512d score = _mm512_fmadd_pd(
      _mm512_loadu_pd(mean + index), slope, intercept);
    _mm512_storeu_pd(out + index, wide_kernel::upper_tail(score));
  }
  if (index < count) {
    double padded_in[8] = {};
    double padded_out[8];
    const std::size_t remainder = count - index;
    for (std::size_t lane = 0; lane < remainder; ++lane) {
      padded_in[lane] = mean[index + lane];
    }
    const __m512d score = _mm512_fmadd_pd(
      _mm512_loadu_pd(padded_in), slope, intercept);
    _mm512_storeu_pd(padded_out, wide_kernel::upper_tail(score));
    for (std::size_t lane = 0; lane < remainder; ++lane) {
      out[index + lane] = padded_out[lane];
    }
  }
}

// One changed boundary: evaluate and validate the row in one pass. Products
// remain untouched until the caller has validated every block of the row.
inline bool single_boundary_normalizers_avx512(
  const double *location, std::size_t count, double offset, double inverse_sd,
  double last, double step, double *value)
{
  const __m512d intercept = _mm512_set1_pd(offset);
  const __m512d slope = _mm512_set1_pd(-inverse_sd);
  const __m512d scale = _mm512_set1_pd(step);
  const __m512d base = _mm512_set1_pd(last);
  const __m512d absolute_base = _mm512_set1_pd(std::fabs(last));
  const __m512d sign = _mm512_set1_pd(-0.0);
  const __m512d maximum = _mm512_set1_pd(std::numeric_limits<double>::max());
  const __m512d minimum = _mm512_set1_pd(std::numeric_limits<double>::min());
  const __m512d ratio = _mm512_set1_pd(1e-8);
  __mmask8 valid = 255;
  std::size_t index = 0;
  for (; index + 8 <= count; index += 8) {
    const __m512d mean = _mm512_loadu_pd(location + index);
    const __m512d score = _mm512_fmadd_pd(mean, slope, intercept);
    const __m512d contribution = _mm512_mul_pd(scale, wide_kernel::upper_tail(score));
    const __m512d normalizer = _mm512_add_pd(base, contribution);
    const __m512d magnitude = _mm512_add_pd(absolute_base,
      _mm512_andnot_pd(sign, contribution));
    _mm512_storeu_pd(value + index, normalizer);
    __mmask8 ok = _mm512_cmp_pd_mask(_mm512_andnot_pd(sign, mean), maximum, _CMP_LE_OQ);
    ok &= _mm512_cmp_pd_mask(normalizer, maximum, _CMP_LE_OQ);
    ok &= _mm512_cmp_pd_mask(normalizer, minimum, _CMP_GT_OQ);
    ok &= _mm512_cmp_pd_mask(normalizer,
      _mm512_mul_pd(ratio, magnitude), _CMP_GT_OQ);
    valid &= ok;
  }
  bool all = valid == 255;
  if (index < count) {
    // Keep the existing padded tail evaluation and scalar remainder arithmetic.
    double tail[8];
    upper_tail_affine_avx512(location + index, count - index, offset, inverse_sd, tail);
    for (std::size_t lane = 0; index < count; ++index, ++lane) {
      const double contribution = step * tail[lane];
      value[index] = last;
      value[index] += contribution;
      double magnitude = std::fabs(last);
      magnitude += std::fabs(contribution);
      all &= (std::fabs(location[index]) <= std::numeric_limits<double>::max()) &
             (value[index] <= std::numeric_limits<double>::max()) &
             (value[index] > std::numeric_limits<double>::min()) &
             (value[index] > 1e-8 * magnitude);
    }
  }
  return all;
}


#pragma GCC pop_options
inline bool avx512_available()
{
  static const bool supported = __builtin_cpu_supports("avx512f") &&
    __builtin_cpu_supports("avx512dq") && __builtin_cpu_supports("fma");
  return supported;
}
#endif

// Lanes of the zplot star kernels only (the double-precision star path: its
// step normalizers, coefficient emission, mixture planner, grid and Gaussian
// ordinates). Every other kernel keeps avx2_available() and avx512_available()
// above, which depend on the CPU alone. The star kernels' AVX-512 regions are
// compiled for avx512f, avx512dq, avx512vl, avx2 and fma, so their predicate
// checks all five. star_lane_cap() is a test and timing switch for the star
// lanes alone: 0 automatic, 1 no AVX-512 (the same as 0 in clang builds, which
// have no AVX-512 star lane; on AArch64 the NEON lane at both), 2 scalar. A
// star call reads star_lane() once and passes that lane to every kernel it
// reaches.
inline std::atomic<int> &star_lane_cap()
{
  static std::atomic<int> cap{0};
  return cap;
}

// The CPU features the star kernels' target regions use, and each star lane's
// requirement as a pure function of them. The runtime predicates below pass the
// detected features; RoBMA_selnorm_star_requirements passes given ones, so the
// tests pin the requirements on any CPU.
struct StarCpuFeatures {
  bool avx512f, avx512dq, avx512vl, avx2, fma;
};

inline bool star_avx512_supported_by(const StarCpuFeatures &cpu)
{
  return cpu.avx512f && cpu.avx512dq && cpu.avx512vl && cpu.avx2 && cpu.fma;
}

inline bool star_avx2_supported_by(const StarCpuFeatures &cpu)
{
  return cpu.avx2 && cpu.fma;
}

#if SELNORM_STAR_HAS_X86
// __builtin_cpu_init() makes the detection independent of constructor order
// (GCC's libgcc and clang's compiler-rt both fill the CPU model in one); both
// compilers accept these feature names.
inline StarCpuFeatures star_detect_cpu_features()
{
  __builtin_cpu_init();
  return {__builtin_cpu_supports("avx512f") != 0, __builtin_cpu_supports("avx512dq") != 0,
    __builtin_cpu_supports("avx512vl") != 0, __builtin_cpu_supports("avx2") != 0,
    __builtin_cpu_supports("fma") != 0};
}

// The CPU's features, detected once into one immutable record (a function-local
// static, initialised thread-safely on first use) that every star predicate
// reads.
inline const StarCpuFeatures &star_cpu_features()
{
  static const StarCpuFeatures features = star_detect_cpu_features();
  return features;
}
#endif

// Whether the CPU, the operating system and the build support each star lane
// (ignoring the cap).
inline bool star_avx512_supported()
{
#if SELNORM_STAR_HAS_AVX512
  return star_avx512_supported_by(star_cpu_features());
#else
  return false;
#endif
}

inline bool star_avx2_supported()
{
#if SELNORM_STAR_HAS_X86
  return star_avx2_supported_by(star_cpu_features());
#else
  return false;
#endif
}

// The NEON lane exists in every AArch64 build by GCC or clang whose target has
// Advanced SIMD: it is part of the base architecture, so the lane needs no
// run-time check.
inline bool star_neon_supported()
{
  return SELNORM_STAR_HAS_NEON != 0;
}

// The star lane in use: 3 NEON, 2 AVX-512, 1 AVX2, 0 scalar, from one read of
// the cap, so a cap changed by another thread meanwhile gives one coherent lane.
inline int star_lane()
{
  const int cap = star_lane_cap().load(std::memory_order_relaxed);
  if (star_neon_supported()) return cap <= 1 ? 3 : 0;
  if (cap == 0 && star_avx512_supported()) return 2;
  if (cap <= 1 && star_avx2_supported()) return 1;
  return 0;
}

// Whether the older tail helpers (upper_tail_affine below, and with it the
// original telescoped batch routine step_normalizer_batch_telescoping) run a
// vector lane of the tail kernel in this build on this CPU. They have one only
// in GCC x86-64 builds (SELNORM_TAIL_HAS_AVX2), on a CPU with AVX2 and FMA,
// which every star vector lane of such a build also needs; its bits are those
// of the star AVX2 and AVX-512 lanes' tails, while the scalar lane's tails
// differ from them in the last bits. Elsewhere (clang, AArch64) the original
// routine runs the scalar lane's tails.
inline bool older_tail_vector()
{
#if SELNORM_TAIL_HAS_AVX2
  return avx2_available();
#else
  return false;
#endif
}

// A rounded double kept apart from the operation that uses it, so a build
// that contracts a product and a sum into a fused multiply-add (GCC's default
// -ffp-contract=fast with FMA in the target) still rounds the product on its
// own, as the matching vector kernels of the star path do (planner moments,
// table polynomials, group recurrences). The star path's child locations do
// not use it: they follow the original path's expression and its contraction
// (selnorm_star_lanes::*::location).
SELNORM_TAIL_INLINE double separate_rounding(double value)
{
#if defined(__GNUC__) && defined(__x86_64__)
  __asm__("" : "+x"(value));
#elif defined(__GNUC__) && defined(__aarch64__)
  __asm__("" : "+w"(value));
#else
  volatile double kept = value;
  value = kept;
#endif
  return value;
}

// out[i] = Q(offset - mean[i] * inverse_sd). `scalar` forces the fallback lane
// that builds without the vector region use, so the tests can certify it on
// any machine.
inline void upper_tail_affine(const double *mean, std::size_t count,
                              double offset, double inverse_sd, double *out,
                              bool scalar = false)
{
#if SELNORM_TAIL_HAS_AVX2
  if (!scalar && count >= 8 && avx512_available()) {
    upper_tail_affine_avx512(mean, count, offset, inverse_sd, out);
    return;
  }
  if (!scalar && avx2_available()) {
    upper_tail_affine_avx2(mean, count, offset, inverse_sd, out);
    return;
  }
#endif
  // std::fma here is deliberate, and is the one place the lane keeps it: the
  // AVX2 region forms the same score with a fused multiply-add, so this lane
  // forms the score with the same single rounding (the kernel that follows
  // can still differ in the last bits through Lane::fused). Without hardware
  // FMA it becomes a library call: 18.4 ns per value against 9.2 ns with -mfma,
  // over 1e7 arguments at -O2 with the vector region forced off. That is the
  // price of the shared score on such a build, and the lane is still ahead of
  // the library erfc it replaces (23.0 ns in the same harness).
  for (std::size_t index = 0; index < count; ++index) {
    const double score = std::fma(-mean[index], inverse_sd, offset);
    // NaN must not reach the scalar kernel's integer conversions.
    out[index] = std::isnan(score) ? score : scalar_kernel::upper_tail(score);
  }
}

// value[i] += step * tail[i] and magnitude[i] += |step * tail[i]|: one changed
// boundary of the step normalizers of a block.
inline void accumulate_boundary(const double *tail, std::size_t count,
                                double step, double *value, double *magnitude)
{
#if SELNORM_TAIL_HAS_AVX2
  if (avx2_available()) {
    accumulate_boundary_avx2(tail, count, step, value, magnitude);
    return;
  }
#endif
  for (std::size_t index = 0; index < count; ++index) {
    const double contribution = step * tail[index];
    value[index] += contribution;
    magnitude[index] += std::fabs(contribution);
  }
}

// Whether every location is finite and every value passes the checks of the
// batch step normalizer (finite, above the smallest normal, above 1e-8 of its
// magnitude).
inline bool validate_normalizers(const double *location, const double *value,
                                 const double *magnitude, std::size_t count)
{
#if SELNORM_TAIL_HAS_AVX2
  if (avx2_available()) return validate_normalizers_avx2(location, value, magnitude, count);
#endif
  // Constants keep the branch-free '&' operands free of calls, which clang
  // reports as -Wbitwise-instead-of-logical.
  constexpr double largest  = std::numeric_limits<double>::max();
  constexpr double smallest = std::numeric_limits<double>::min();
  bool valid = true;
  for (std::size_t index = 0; index < count; ++index) {
    valid &= (std::fabs(location[index]) <= largest) &
             (value[index] <= largest) &
             (value[index] > smallest) &
             (value[index] > 1e-8 * magnitude[index]);
  }
  return valid;
}

// The scalar fallback retains the general path's tail, accumulation and
// validation passes. The two scratch arrays are unused by the vector path.
inline bool single_boundary_normalizers(
  const double *location, std::size_t count, double offset, double inverse_sd,
  double last, double step, double *value, double *tail, double *magnitude)
{
#if SELNORM_TAIL_HAS_AVX2
  if (count >= 8 && avx512_available()) {
    return single_boundary_normalizers_avx512(location, count, offset, inverse_sd,
                                            last, step, value);
  }
  if (avx2_available()) {
    return single_boundary_normalizers_avx2(location, count, offset, inverse_sd,
                                            last, step, value);
  }
#endif
  for (std::size_t index = 0; index < count; ++index) {
    value[index] = last;
    magnitude[index] = std::fabs(last);
  }
  upper_tail_affine(location, count, offset, inverse_sd, tail);
  accumulate_boundary(tail, count, step, value, magnitude);
  return validate_normalizers(location, value, magnitude, count);
}

// product[i] *= value[i]; false when an updated product leaves [2^-960, 2^960].
inline bool multiply_products(const double *value, std::size_t count, double *product)
{
#if SELNORM_TAIL_HAS_AVX2
  if (avx2_available()) return multiply_products_avx2(value, count, product);
#endif
  bool valid = true;
  for (std::size_t index = 0; index < count; ++index) {
    const double updated = product[index] * value[index];
    product[index] = updated;
    valid &= (updated >= 0x1p-960) & (updated <= 0x1p960);
  }
  return valid;
}

}  // namespace selnorm_tail

#endif
