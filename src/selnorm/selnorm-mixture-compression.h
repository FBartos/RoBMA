#ifndef ROBMA_SELNORM_MIXTURE_COMPRESSION_H
#define ROBMA_SELNORM_MIXTURE_COMPRESSION_H

// Order-seven density-grid compression. The caller retains the
// original Gaussian evaluator, selection weights, SE Jacobian and mass checks.
// Bounds use conventional floating-point analysis, not an interval guarantee
// for library transcendental functions. No likelihood or RNG uses this plan.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <new>
#include <utility>
#include <type_traits>
#include <vector>

#include "selnorm-tail.h"

namespace selnorm_mixture_compression_detail {
constexpr long double phi_zero = 0.398942280401432677939946059934381868L;
constexpr long double phi_one = 0.241970724519143349797830192935560655L;
constexpr long double pi = 3.141592653589793238462643383279502884L;
constexpr long double eighth_constant = phi_zero / 384.0L;

inline long double round_up(long double value)
{
  return value == 0.0L ? value : std::nextafter(value,
    std::numeric_limits<long double>::infinity());
}

inline long double gamma(long double operations, long double epsilon)
{
  const long double product = operations * epsilon;
  return product < 1.0L ? product / (1.0L - product) :
    std::numeric_limits<long double>::infinity();
}

template<typename Value>
inline bool normal_or_zero(Value value)
{
  return std::isfinite(value) && (value == 0.0L || std::isnormal(value));
}

// sup |t^k phi(t)|. Prepared once, not in the grouping or grid loop.
inline std::array<long double, 8> const &monomial_bound()
{
  static const std::array<long double, 8> values = [] {
    std::array<long double, 8> out{};
    out[0] = phi_zero;
    for (int k = 1; k < 8; ++k) out[k] = phi_zero *
      std::exp(0.5L * k * (std::log(static_cast<long double>(k)) - 1.0L));
    return out;
  }();
  return values;
}

// sup |phi^(k)| / k!, using exact even bounds and Fourier odd bounds.
inline std::array<long double, 8> derivative_bound()
{
  return {phi_zero, phi_one, phi_zero / 2, 1 / (3 * pi),
    phi_zero / 8, 1 / (15 * pi), phi_zero / 48, 1 / (105 * pi)};
}

template<typename Accumulation>
inline std::array<long double, 8> polynomial(
    std::array<Accumulation, 9> const &input, bool absolute)
{
  // Coefficient construction retains the existing long-double arithmetic.
  std::array<long double, 9> m;
  for (int k = 0; k <= 8; ++k) m[k] = input[k];
  const long double sign = absolute ? 1.0L : -1.0L;
  return {m[0] + sign*m[2]/2 + m[4]/8 + sign*m[6]/48,
    m[1] + sign*m[3]/2 + m[5]/8 + sign*m[7]/48,
    m[2]/2 + sign*m[4]/4 + m[6]/16,
    m[3]/6 + sign*m[5]/12 + m[7]/48,
    m[4]/24 + sign*m[6]/48,
    m[5]/120 + sign*m[7]/240, m[6]/720, m[7]/5040};
}

template<typename Accumulation> struct Bin {
  std::array<Accumulation, 9> moment{}, absolute_moment{};
  double center = 0, minimum = 0, maximum = 0;
  std::size_t count = 0;
};
template<typename Accumulation> struct Assignment { std::size_t original, bin; Accumulation weight; };

// Moments of the retained components [begin, end) of one bin about `center`:
// weight c / largest (as c * inverse_largest), offset (mean - center) / sd (as
// a product with inverse_sd), powers and terms through the eighth, with the
// planner's range checks. Sums are added to the bin; false on a failed check.
inline bool linear_run_scalar(double const *mean, double const *coefficient,
    std::size_t begin, std::size_t end, double inverse_largest, double inverse_sd,
    Bin<double> &bin)
{
  double moment[9] = {}, absolute[9] = {};
  double low = mean[begin], high = mean[begin];
  for (std::size_t i = begin; i < end; ++i) {
    const double weight = coefficient[i] * inverse_largest;
    if (!(weight > 0) || !std::isnormal(weight)) return false;
    const double offset = (mean[i] - bin.center) * inverse_sd;
    if (!normal_or_zero(offset) || (offset == 0 && mean[i] != bin.center)) return false;
    double power = 1.0, term = weight;
    moment[0] += term;
    for (int k = 1; k <= 7; k += 2) {
      power *= offset;
      term = weight * power;
      moment[k] += term;
      absolute[k] += std::abs(term);
      power *= offset;
      term = weight * power;
      moment[k + 1] += term;
    }
    if (!normal_or_zero(power) || (power == 0 && offset != 0) ||
        !normal_or_zero(term) || (term == 0 && power != 0)) return false;
    low = std::min(low, mean[i]);
    high = std::max(high, mean[i]);
  }
  for (int k = 0; k <= 8; ++k) {
    bin.moment[k] += moment[k];
    bin.absolute_moment[k] += absolute[k];
  }
  bin.minimum = std::min(bin.minimum, low);
  bin.maximum = std::max(bin.maximum, high);
  bin.count += end - begin;
  return true;
}

#if SELNORM_TAIL_HAS_AVX2
#pragma GCC push_options
#pragma GCC target("avx512f,avx512dq,avx512vl,avx2,fma")
// The same, eight components at a time (a short last block masked); the sums
// are the same terms in another order.
inline bool linear_run_avx512(double const *mean, double const *coefficient,
    std::size_t begin, std::size_t end, double inverse_largest, double inverse_sd,
    Bin<double> &bin)
{
  const __m512d zero = _mm512_setzero_pd();
  const __m512d infinity = _mm512_set1_pd(std::numeric_limits<double>::infinity());
  const __m512d smallest = _mm512_set1_pd(std::numeric_limits<double>::min());
  const __m512d center = _mm512_set1_pd(bin.center);
  const __m512d scale = _mm512_set1_pd(inverse_largest), inverse = _mm512_set1_pd(inverse_sd);
  const auto normal_or_zero_mask = [&](__m512d x) {
    const __m512d magnitude = _mm512_abs_pd(x);
    return _mm512_cmp_pd_mask(magnitude, infinity, _CMP_LT_OQ) &
      (_mm512_cmp_pd_mask(magnitude, smallest, _CMP_GE_OQ) | _mm512_cmp_pd_mask(x, zero, _CMP_EQ_OQ));
  };
  __m512d moment[9], absolute[4];
  for (int k = 0; k <= 8; ++k) moment[k] = zero;
  for (int k = 0; k < 4; ++k) absolute[k] = zero;
  __m512d low = _mm512_set1_pd(mean[begin]), high = low;
  for (std::size_t start = begin; start < end; start += 8) {
    const std::size_t lanes = std::min<std::size_t>(8, end - start);
    const __mmask8 active = static_cast<__mmask8>((1u << lanes) - 1u);
    const __m512d location = _mm512_mask_loadu_pd(center, active, mean + start);
    const __m512d weight = _mm512_mul_pd(_mm512_maskz_loadu_pd(active, coefficient + start), scale);
    const __m512d offset = _mm512_mul_pd(_mm512_sub_pd(location, center), inverse);
    __mmask8 valid = _mm512_cmp_pd_mask(weight, smallest, _CMP_GE_OQ) &
      _mm512_cmp_pd_mask(weight, infinity, _CMP_LT_OQ) & normal_or_zero_mask(offset);
    valid &= static_cast<__mmask8>(~(_mm512_cmp_pd_mask(offset, zero, _CMP_EQ_OQ) &
      _mm512_cmp_pd_mask(location, center, _CMP_NEQ_UQ)));
    __m512d power = offset, term = _mm512_mul_pd(weight, power);
    moment[0] = _mm512_add_pd(moment[0], weight);
    for (int k = 1; k <= 7; k += 2) {
      if (k > 1) {
        power = _mm512_mul_pd(power, offset);
        term = _mm512_mul_pd(weight, power);
      }
      moment[k] = _mm512_add_pd(moment[k], term);
      absolute[k / 2] = _mm512_add_pd(absolute[k / 2], _mm512_abs_pd(term));
      power = _mm512_mul_pd(power, offset);
      term = _mm512_mul_pd(weight, power);
      moment[k + 1] = _mm512_add_pd(moment[k + 1], term);
    }
    const __mmask8 power_zero = _mm512_cmp_pd_mask(power, zero, _CMP_EQ_OQ);
    valid &= normal_or_zero_mask(power) & static_cast<__mmask8>(~(power_zero &
      _mm512_cmp_pd_mask(offset, zero, _CMP_NEQ_UQ)));
    valid &= normal_or_zero_mask(term) & static_cast<__mmask8>(~(_mm512_cmp_pd_mask(term, zero, _CMP_EQ_OQ) &
      static_cast<__mmask8>(~power_zero)));
    if ((valid & active) != active) return false;
    low = _mm512_mask_min_pd(low, active, low, location);
    high = _mm512_mask_max_pd(high, active, high, location);
  }
  for (int k = 0; k <= 8; ++k) bin.moment[k] += _mm512_reduce_add_pd(moment[k]);
  for (int k = 1; k <= 7; k += 2) bin.absolute_moment[k] += _mm512_reduce_add_pd(absolute[k / 2]);
  bin.minimum = std::min(bin.minimum, _mm512_reduce_min_pd(low));
  bin.maximum = std::max(bin.maximum, _mm512_reduce_max_pd(high));
  bin.count += end - begin;
  return true;
}

// The same, accumulating each bin's sums in eight-lane partial sums (15
// vectors per bin: nine moments, four odd absolute moments, minimum and
// maximum) that are reduced once per bin by linear_bins_reduce.
inline bool linear_run_avx512_lanes(double const *mean, double const *coefficient,
    std::size_t begin, std::size_t end, double inverse_largest, double inverse_sd,
    double center_value, double *lanes)
{
  const __m512d zero = _mm512_setzero_pd();
  const __m512d infinity = _mm512_set1_pd(std::numeric_limits<double>::infinity());
  const __m512d smallest = _mm512_set1_pd(std::numeric_limits<double>::min());
  const __m512d center = _mm512_set1_pd(center_value);
  const __m512d scale = _mm512_set1_pd(inverse_largest), inverse = _mm512_set1_pd(inverse_sd);
  const auto normal_or_zero_mask = [&](__m512d x) {
    const __m512d magnitude = _mm512_abs_pd(x);
    return _mm512_cmp_pd_mask(magnitude, infinity, _CMP_LT_OQ) &
      (_mm512_cmp_pd_mask(magnitude, smallest, _CMP_GE_OQ) | _mm512_cmp_pd_mask(x, zero, _CMP_EQ_OQ));
  };
  __m512d moment[9], absolute[4];
  for (int k = 0; k <= 8; ++k) moment[k] = _mm512_loadu_pd(lanes + 8 * k);
  for (int k = 0; k < 4; ++k) absolute[k] = _mm512_loadu_pd(lanes + 8 * (9 + k));
  __m512d low = _mm512_loadu_pd(lanes + 8 * 13), high = _mm512_loadu_pd(lanes + 8 * 14);
  for (std::size_t start = begin; start < end; start += 8) {
    const std::size_t count = std::min<std::size_t>(8, end - start);
    const __mmask8 active = static_cast<__mmask8>((1u << count) - 1u);
    const __m512d location = _mm512_mask_loadu_pd(center, active, mean + start);
    const __m512d weight = _mm512_mul_pd(_mm512_maskz_loadu_pd(active, coefficient + start), scale);
    const __m512d offset = _mm512_mul_pd(_mm512_sub_pd(location, center), inverse);
    __mmask8 valid = _mm512_cmp_pd_mask(weight, smallest, _CMP_GE_OQ) &
      _mm512_cmp_pd_mask(weight, infinity, _CMP_LT_OQ) & normal_or_zero_mask(offset);
    valid &= static_cast<__mmask8>(~(_mm512_cmp_pd_mask(offset, zero, _CMP_EQ_OQ) &
      _mm512_cmp_pd_mask(location, center, _CMP_NEQ_UQ)));
    __m512d power = offset, term = _mm512_mul_pd(weight, power);
    moment[0] = _mm512_add_pd(moment[0], weight);
    for (int k = 1; k <= 7; k += 2) {
      if (k > 1) {
        power = _mm512_mul_pd(power, offset);
        term = _mm512_mul_pd(weight, power);
      }
      moment[k] = _mm512_add_pd(moment[k], term);
      absolute[k / 2] = _mm512_add_pd(absolute[k / 2], _mm512_abs_pd(term));
      power = _mm512_mul_pd(power, offset);
      term = _mm512_mul_pd(weight, power);
      moment[k + 1] = _mm512_add_pd(moment[k + 1], term);
    }
    const __mmask8 power_zero = _mm512_cmp_pd_mask(power, zero, _CMP_EQ_OQ);
    valid &= normal_or_zero_mask(power) & static_cast<__mmask8>(~(power_zero &
      _mm512_cmp_pd_mask(offset, zero, _CMP_NEQ_UQ)));
    valid &= normal_or_zero_mask(term) & static_cast<__mmask8>(~(_mm512_cmp_pd_mask(term, zero, _CMP_EQ_OQ) &
      static_cast<__mmask8>(~power_zero)));
    if ((valid & active) != active) return false;
    low = _mm512_mask_min_pd(low, active, low, location);
    high = _mm512_mask_max_pd(high, active, high, location);
  }
  for (int k = 0; k <= 8; ++k) _mm512_storeu_pd(lanes + 8 * k, moment[k]);
  for (int k = 0; k < 4; ++k) _mm512_storeu_pd(lanes + 8 * (9 + k), absolute[k]);
  _mm512_storeu_pd(lanes + 8 * 13, low);
  _mm512_storeu_pd(lanes + 8 * 14, high);
  return true;
}

inline void linear_bins_reduce(std::vector<Bin<double>> &bins, double const *lanes)
{
  for (std::size_t index = 0; index < bins.size(); ++index) {
    Bin<double> &bin = bins[index];
    if (bin.count == 0) continue;
    const double *own = lanes + 120 * index;
    for (int k = 0; k <= 8; ++k) bin.moment[k] = _mm512_reduce_add_pd(_mm512_loadu_pd(own + 8 * k));
    for (int k = 1; k <= 7; k += 2) bin.absolute_moment[k] = _mm512_reduce_add_pd(_mm512_loadu_pd(own + 8 * (9 + k / 2)));
    bin.minimum = _mm512_reduce_min_pd(_mm512_loadu_pd(own + 8 * 13));
    bin.maximum = _mm512_reduce_max_pd(_mm512_loadu_pd(own + 8 * 14));
  }
}
#pragma GCC pop_options
#endif
}

struct SelNormGaussianMomentGroup {
  double mean = 0;
  std::array<double, 8> coefficient{};
  std::array<long double, 8> coefficient_long{};
  long double scaled_mass = 0, scaled_error = 0;
  long double minimum_offset = 0, maximum_offset = 0;
  long double tail_radius = std::numeric_limits<long double>::infinity();
  std::size_t source_begin = 0, source_count = 0;
  bool double_safe = false, omit_all = false, constant = false;
};

struct SelNormMixtureCompression {
  std::vector<SelNormGaussianMomentGroup> groups;
  // Each group's range indexes this array; entries index the ORIGINAL input.
  // Input arrays are not copied or owned. The core retains them for fallback.
  std::vector<std::size_t> source_index;
  long double log_scale = 0, absolute_error = 0;
  long double input_omission_mass = 0; // Incremental loss, not all compression L1 error.
  double sd = 0;
  std::size_t input_components = 0;
};

namespace selnorm_mixture_compression_detail {
// Fixed-width midpoint bins, moments, polynomial coefficients, tail radii and
// the error bound from positive weights relative to exp(log_scale). Shared by
// the log-coefficient planner and the linear-coefficient planner of the
// double-precision star path; `linear` adds that path's evaluation charges.
struct LinearCharges {
  long double coefficient_error = 0; // relative error of each weight
  long double polynomial_point = 0;  // ordinate and products at a polynomial point
  long double exact_point = 0;       // ordinate and products of an exact term
};

// Moment groups, polynomial coefficients, tail radii and the error bound of
// filled bins; the caller adds the source order. `linear` adds the charges of
// the double-precision star path.
template<typename Accumulation>
inline bool bins_to_plan(std::vector<Bin<Accumulation>> &bins, std::size_t bin_count,
    std::size_t count, std::size_t positive, long double log_scale, long double weight_cost,
    double sd, std::size_t omitted, long double omission_error, long double omission_mass,
    long double original_allowance, long double maximum_absolute_error,
    LinearCharges const *linear, SelNormMixtureCompression &plan,
    std::vector<std::size_t> &bin_group)
{
  const bool lean = linear != nullptr;
  plan.groups.clear();
  plan.source_index.clear();
  plan.log_scale = log_scale;
  plan.sd = sd;
  plan.input_components = count;
  plan.input_omission_mass = omission_mass;
  plan.groups.reserve(bin_count);
  bin_group.assign(bin_count, 0);
  const auto derivative = derivative_bound();
  const auto &monomial = monomial_bound();
  const long double epsilon_long = std::numeric_limits<long double>::epsilon();
  const long double epsilon_double = std::numeric_limits<double>::epsilon();
  const long double epsilon_accumulator = std::numeric_limits<Accumulation>::epsilon();
  long double total_error = 0.0L, evaluation_error = 0.0L, accumulated = 0.0L;
  // The same logarithm for every group, evaluated once.
  const long double log_sd = std::log(static_cast<long double>(sd));
  std::size_t packed = 0;
  for (std::size_t index = 0; index < bin_count; ++index) {
    Bin<Accumulation> &bin = bins[index];
    if (bin.count == 0) continue;
    // Positive weights and even powers give identical signed/absolute sums.
    // Retain the original source order and conservative arithmetic bound.
    for (int k = 0; k <= 8; k += 2) bin.absolute_moment[k] = bin.moment[k];
    // Positive absolute sums cannot recover from overflow. An overflowed
    // signed sum remains nonfinite too; check once before any exact-mean
    // reset or coefficient construction, preserving the failure path.
    for (int k = 0; k <= 8; ++k) {
      if (!std::isfinite(bin.moment[k]) || !std::isfinite(bin.absolute_moment[k])) return false;
    }
    SelNormGaussianMomentGroup group;
    group.source_begin = packed;
    group.source_count = bin.count;
    packed += bin.count;
    // Identical original means need only a Gaussian mass sum. This is exact
    // structural equality, not a small-variance/rank threshold.
    if (bin.minimum == bin.maximum) {
      group.constant = true;
      bin.center = bin.minimum;
      for (int k = 1; k <= 8; ++k) bin.moment[k] = bin.absolute_moment[k] = 0;
    }
    group.mean = bin.center;
    group.scaled_mass = bin.moment[0];
    const long double low_offset = (static_cast<long double>(bin.minimum) - group.mean) / sd;
    const long double high_offset = (static_cast<long double>(bin.maximum) - group.mean) / sd;
    const long double offset_gamma = gamma(4, epsilon_long);
    group.minimum_offset = std::nextafter(low_offset - offset_gamma * std::abs(low_offset),
      -std::numeric_limits<long double>::infinity());
    group.maximum_offset = std::nextafter(high_offset + offset_gamma * std::abs(high_offset),
      std::numeric_limits<long double>::infinity());
    group.coefficient_long = polynomial(bin.moment, false);
    const auto absolute_coefficient = polynomial(bin.absolute_moment, true);
    group.double_safe = true;
    long double casting = 0.0L, polynomial_envelope = 0.0L, moment_error = 0.0L;
    for (int k = 0; k < 8; ++k) {
      if (!normal_or_zero(group.coefficient_long[k])) return false;
      group.coefficient[k] = static_cast<double>(group.coefficient_long[k]);
      group.double_safe = group.double_safe && std::isfinite(group.coefficient[k]) &&
        (group.coefficient[k] == 0 ? group.coefficient_long[k] == 0 : std::isnormal(group.coefficient[k]));
      if (std::isfinite(group.coefficient[k])) casting +=
        std::abs(group.coefficient_long[k] - static_cast<long double>(group.coefficient[k])) * monomial[k];
      polynomial_envelope += absolute_coefficient[k] * monomial[k];
      moment_error += bin.absolute_moment[k] * derivative[k];
    }
    // A double offset of the linear path (difference and product with the
    // rounded reciprocal of sd) carries 3u instead of u; through the eighth
    // power that adds 16u, eight epsilons, per component.
    long double sum_gamma = gamma((lean ? 32.0L : 24.0L) * (bin.count + 1) + weight_cost,
      epsilon_accumulator);
    if constexpr (std::is_same<Accumulation, double>::value) {
      // Express the forward bound using computed absolute moments. This
      // inflation also covers an underestimated positive absolute sum.
      if (!(sum_gamma < 1.0L)) return false;
      sum_gamma /= 1.0L - sum_gamma;
    }
    // Offset arithmetic, powers through eight and signed/absolute sums.
    long double error = eighth_constant * bin.absolute_moment[8] * (1 + sum_gamma) +
      sum_gamma * moment_error;
    // At most four terms form each coefficient. Evaluation includes seven
    // Horner stages, t casting, and the final Gaussian multiplication.
    error += gamma(16, epsilon_long) * polynomial_envelope;
    error += gamma(32, epsilon_long) * polynomial_envelope;
    if (group.double_safe) error += casting + gamma(32, epsilon_double) * polynomial_envelope;
    error = round_up(error / sd);
    if (!std::isfinite(error) || error < 0 || (bin.count > 1 && !std::isnormal(error))) return false;
    // A singleton always uses its original coefficient/primitive in core.
    group.scaled_error = bin.count == 1 ? 0.0L : error;
    if (linear != nullptr) {
      // Double-precision evaluation of the star path, outside the polynomial
      // and tail decisions above: a polynomial point adds the ordinate and its
      // products; an exact point (or a singleton) sums the original weights,
      // each with its coefficient error, the same ordinate charge and an
      // extended-precision sum. Either may occur at a point, so both are
      // charged; the bound covers the larger.
      // Positive terms in long double; the sums are inflated for their own
      // roundings once, after the last group.
      const long double mass_bound = bin.moment[0] * (1 + sum_gamma);
      long double charge = (linear->coefficient_error + linear->exact_point +
        gamma(static_cast<long double>(bin.count) + 2, epsilon_long)) * mass_bound * phi_zero;
      if (bin.count > 1) charge += linear->polynomial_point * polynomial_envelope;
      evaluation_error += charge;
      // Largest value this group adds to the double point sum.
      accumulated += bin.count > 1 ? polynomial_envelope : mass_bound * phi_zero;
    }
    if (group.scaled_error > 0) {
      const long double mass_upper = round_up(group.scaled_mass * (1 + sum_gamma));
      const long double radius_square = 2 * (std::log(mass_upper) + std::log(phi_zero) -
        log_sd - std::log(group.scaled_error));
      if (!std::isfinite(radius_square)) return false;
      group.omit_all = radius_square <= 0;
      group.tail_radius = group.omit_all ? 0.0L :
        std::nextafter(std::sqrt(radius_square), std::numeric_limits<long double>::infinity());
    }
    total_error = round_up(total_error + group.scaled_error);
    bin_group[index] = plan.groups.size();
    plan.groups.push_back(group);
  }
  if (linear != nullptr) {
    // Each group adds at most one positive double term to a point's sum, so
    // the sum's rounding is within gamma(groups) of the sum of the bounds.
    // At most eight roundings per group (mass bound, charge, sums) in long
    // double, then the division by sd.
    const long double sums = gamma(8.0L * static_cast<long double>(plan.groups.size()) + 4, epsilon_long);
    const long double sum_error = gamma(static_cast<long double>(plan.groups.size()) + 1,
      epsilon_double / 2) * accumulated;
    evaluation_error = round_up((evaluation_error + sum_error) * (1 + sums) / sd);
    if (!std::isfinite(evaluation_error)) return false;
    if (evaluation_error > 0) total_error = round_up(total_error + evaluation_error);
  }
  if (plan.groups.size() * 2 > positive || packed != positive ||
      !std::isfinite(total_error) || total_error < 0) return false;
  plan.absolute_error = total_error == 0 ? 0.0L :
    round_up(std::exp(log_scale + std::log(total_error)));
  if (!std::isfinite(plan.absolute_error) ||
      (total_error > 0 && !(plan.absolute_error > 0)) ||
      plan.absolute_error > maximum_absolute_error) return false;
  if (omitted > 0) plan.absolute_error = round_up(plan.absolute_error + omission_error);
  if (!std::isfinite(plan.absolute_error) || plan.absolute_error > original_allowance) return false;
  return true;
}

template<typename Accumulation>
inline bool moment_bins(
    double const *mean, std::vector<Assignment<Accumulation>> &assignments,
    std::size_t count, std::size_t positive, double minimum, double maximum,
    long double log_scale, long double total_mass, long double weight_cost, double sd,
    std::size_t omitted, long double omission_error, long double omission_mass,
    long double original_allowance, long double maximum_absolute_error,
    LinearCharges const *linear, SelNormMixtureCompression *out)
{
  if (!(total_mass > 0) || !std::isfinite(total_mass)) return false;
  // Reserve half the allowance for arithmetic. Actual moments below, not
  // this scheduling formula, determine the returned error bound.
  const long double log_half_width = (std::log(maximum_absolute_error) + std::log(static_cast<long double>(sd)) -
    log_scale - std::log(total_mass) -
    std::log(2 * eighth_constant)) / 8;
  const long double width = 2 * static_cast<long double>(sd) * std::exp(log_half_width);
  if (!(width > 0) || !std::isfinite(width)) return false;
  const long double span = static_cast<long double>(maximum) - minimum;
  const long double last_bin = std::floor(span / width);
  if (!std::isfinite(last_bin) || last_bin < 0 ||
      last_bin >= static_cast<long double>(positive / 2)) return false;
  const std::size_t bin_count = static_cast<std::size_t>(last_bin) + 1;
  std::vector<Bin<Accumulation>> bins(bin_count);
  for (Assignment<Accumulation> &assignment : assignments) {
    const std::size_t i = assignment.original;
    // The guards admit nonnegative positions below an integer bound. The
    // conversion then has the same result as floor followed by conversion.
    const long double position = (static_cast<long double>(mean[i]) - minimum) / width;
    if (!(position >= 0) || position >= bin_count) return false;
    const std::size_t index = static_cast<std::size_t>(position);
    Bin<Accumulation> &bin = bins[index];
    if (bin.count == 0) {
      bin.center = static_cast<double>(static_cast<long double>(minimum) +
        (static_cast<long double>(index) + 0.5L) * width);
      if (!std::isfinite(bin.center)) return false;
      bin.minimum = bin.maximum = mean[i];
    }
    const Accumulation weight = assignment.weight;
    const long double original_offset = (static_cast<long double>(mean[i]) - bin.center) / sd;
    const Accumulation offset = static_cast<Accumulation>(original_offset);
    if (!normal_or_zero(offset) || (offset == 0 && original_offset != 0)) return false;
    Accumulation power = 1.0, term = 0.0;
    term = weight * power;
    bin.moment[0] += term;
    for (int k = 1; k <= 7; k += 2) {
      power *= offset;
      term = weight * power;
      bin.moment[k] += term;
      bin.absolute_moment[k] += std::abs(term);
      power *= offset;
      term = weight * power;
      bin.moment[k + 1] += term;
    }
    // Magnitudes of successive powers/terms are monotone: for |offset|<=1
    // the last ones are smallest, otherwise largest. Starting weight and
    // power are normal, so these endpoints certify every intermediate.
    // A zero offset has exact zero higher powers and needs no exception.
    if (!normal_or_zero(power) || (power == 0 && offset != 0) ||
        !normal_or_zero(term) || (term == 0 && power != 0)) return false;
    bin.minimum = std::min(bin.minimum, mean[i]);
    bin.maximum = std::max(bin.maximum, mean[i]);
    ++bin.count;
    assignment.bin = index;
  }

  SelNormMixtureCompression plan;
  std::vector<std::size_t> bin_group;
  if (!bins_to_plan(bins, bin_count, count, positive, log_scale, weight_cost, sd, omitted,
      omission_error, omission_mass, original_allowance, maximum_absolute_error, linear,
      plan, bin_group)) return false;
  plan.source_index.resize(positive);
  std::vector<std::size_t> next(plan.groups.size());
  for (std::size_t group = 0; group < plan.groups.size(); ++group) next[group] = plan.groups[group].source_begin;
  for (Assignment<Accumulation> const &entry : assignments) plan.source_index[next[bin_group[entry.bin]]++] = entry.original;
  *out = std::move(plan);
  return true;
}

}  // namespace selnorm_mixture_compression_detail

// Prepare fixed-width midpoint bins in linear time: determine the scale,
// compute each exponential once, accumulate bins/moments once, pack indices.
// False leaves *out untouched and selects the existing original-mixture path.
template<typename Accumulation>
inline bool selnorm_compress_gaussian_mixture_accumulate(
    double const *mean, double const *log_coefficient, std::size_t count,
    double sd, long double maximum_absolute_error, SelNormMixtureCompression *out)
{
  using namespace selnorm_mixture_compression_detail;
  if (out == nullptr || mean == nullptr || log_coefficient == nullptr || count < 8 ||
      !(sd > 0) || !std::isfinite(sd) || !(maximum_absolute_error > 0) ||
      !std::isfinite(maximum_absolute_error)) return false;
  try {
    const double negative_infinity = -std::numeric_limits<double>::infinity();
    const long double original_allowance = maximum_absolute_error;
    long double cutoff = -std::numeric_limits<long double>::infinity();
    long double omitted_coefficient_upper = 0, omitted_height_upper = 0;
    // This schedules at most one quarter of the unchanged PDF allowance.
    // Admission below uses the actual computed cutoff and its explicit bound.
    const long double proposed_cutoff = std::log(original_allowance) +
      std::log(static_cast<long double>(sd)) - std::log(4.0L) -
      std::log(static_cast<long double>(count)) - std::log(phi_zero);
    if (std::isfinite(proposed_cutoff)) {
      const long double coefficient = std::exp(proposed_cutoff);
      if (coefficient > 0 && std::isnormal(coefficient)) {
        const long double upper = round_up(coefficient);
        const long double product = upper * round_up(phi_zero);
        const long double height = round_up(product) / sd;
        if (std::isnormal(product) && height > 0 && std::isnormal(height)) {
          cutoff = proposed_cutoff;
          omitted_coefficient_upper = upper;
          omitted_height_upper = round_up(height);
        }
      }
    }
    std::size_t omitted = 0;
    double largest_log = negative_infinity;
    double minimum = std::numeric_limits<double>::infinity(), maximum = negative_infinity;
    std::size_t positive = 0;
    for (std::size_t i = 0; i < count; ++i) {
      if (!std::isfinite(mean[i]) || std::isnan(log_coefficient[i]) ||
          log_coefficient[i] == std::numeric_limits<double>::infinity()) return false;
      if (log_coefficient[i] == negative_infinity) continue;
      if (static_cast<long double>(log_coefficient[i]) <= cutoff) {
        ++omitted;
        continue;
      }
      ++positive;
      largest_log = std::max(largest_log, log_coefficient[i]);
      minimum = std::min(minimum, mean[i]);
      maximum = std::max(maximum, mean[i]);
    }
    const long double omission_error = omitted == 0 ? 0.0L :
      round_up(static_cast<long double>(omitted) * omitted_height_upper);
    const long double omission_mass = omitted == 0 ? 0.0L :
      round_up(static_cast<long double>(omitted) * omitted_coefficient_upper);
    if (!std::isfinite(omission_error) || !std::isfinite(omission_mass) ||
        !(omission_error < original_allowance)) return false;
    if (positive == 0 && omitted > 0) {
      // A numerically omitted mixture is not a structural zero. Its complete
      // PDF/mass loss remains visible to the unchanged outer accuracy gates.
      SelNormMixtureCompression empty;
      empty.sd = sd;
      empty.input_components = count;
      empty.absolute_error = omission_error;
      empty.input_omission_mass = omission_mass;
      *out = std::move(empty);
      return true;
    }
    if (positive < 8 || !std::isfinite(largest_log)) return false;
    maximum_absolute_error = original_allowance - omission_error;
    const long double log_scale = largest_log;
    std::vector<Assignment<Accumulation>> assignments;
    assignments.reserve(positive);
    long double total_mass = 0, weight_cost = 0;
    for (std::size_t i = 0; i < count; ++i) {
      if (log_coefficient[i] == negative_infinity ||
          static_cast<long double>(log_coefficient[i]) <= cutoff) continue;
      const long double shifted_log = static_cast<long double>(log_coefficient[i]) - log_scale;
      const Accumulation weight = std::exp(static_cast<Accumulation>(shifted_log));
      if (!(weight > 0) || !std::isnormal(weight)) return false;
      if constexpr (std::is_same<Accumulation, double>::value) {
        // Exponent-argument conversion changes relative weight accuracy with
        // |log(weight)|. Charge it explicitly, including ordinary exp rounding.
        weight_cost = std::max(weight_cost, 4.0L + 2.0L * std::abs(shifted_log));
      }
      total_mass += weight;
      assignments.push_back({i, 0, weight});
    }
    return moment_bins<Accumulation>(mean, assignments, count, positive, minimum, maximum,
      log_scale, total_mass, weight_cost, sd, omitted, omission_error, omission_mass,
      original_allowance, maximum_absolute_error, nullptr, out);
  } catch (std::bad_alloc const &) {
    return false;
  }
}

// The guarded double plan must satisfy the original absolute-error allowance.
// Any range, arithmetic or budget failure reruns the original LD computation;
// unsuccessful attempts never change *out. Platforms without extra LD precision
// retain the original implementation directly.
inline bool selnorm_compress_gaussian_mixture(
    double const *mean, double const *log_coefficient, std::size_t count,
    double sd, long double maximum_absolute_error, SelNormMixtureCompression *out)
{
  if constexpr (std::numeric_limits<long double>::digits > std::numeric_limits<double>::digits) {
    if (selnorm_compress_gaussian_mixture_accumulate<double>(mean, log_coefficient,
        count, sd, maximum_absolute_error, out)) return true;
  }
  return selnorm_compress_gaussian_mixture_accumulate<long double>(mean, log_coefficient,
    count, sd, maximum_absolute_error, out);
}

// The same plan from linear coefficients (the double-precision star path):
// the omission cutoff, bins, moments, polynomial coefficients, tail radii and
// error bound of the double planner above, with the largest coefficient as the
// scale instead of a log and a division instead of an exponential per
// component. `coefficient_error` bounds the relative error of every positive
// coefficient; a zero coefficient is a computed underflow whose true value is
// at most `underflow_bound`, so it must fall under the cutoff. The returned
// error also covers the path's double evaluation (LinearCharges). *scale
// receives the largest coefficient; plan.log_scale is its logarithm. False
// leaves *out untouched; the caller then uses the original planner.
// Buffers of the linear planner reused across the rows of one evaluation.
struct SelNormLinearPlanScratch {
  std::vector<selnorm_mixture_compression_detail::Bin<double>> bins;
  std::vector<std::uint32_t> component_bin;
  std::vector<std::size_t> bin_group, next;
  std::vector<double> lanes;
  SelNormMixtureCompression plan;
};

inline bool selnorm_compress_gaussian_mixture_linear(
    double const *mean, double const *coefficient, std::size_t count,
    double sd, long double maximum_absolute_error, long double coefficient_error,
    long double underflow_bound, long double polynomial_point, long double exact_point,
    SelNormMixtureCompression *out, double *scale, SelNormLinearPlanScratch &reuse)
{
  using namespace selnorm_mixture_compression_detail;
  if (out == nullptr || scale == nullptr || mean == nullptr || coefficient == nullptr ||
      count < 8 || !(sd > 0) || !std::isfinite(sd) || !(maximum_absolute_error > 0) ||
      !std::isfinite(maximum_absolute_error) || !(coefficient_error >= 0) ||
      !(coefficient_error < 0.5L) || !(underflow_bound >= 0)) return false;
  try {
    const long double original_allowance = maximum_absolute_error;
    const long double epsilon_double = std::numeric_limits<double>::epsilon();
    // The original planner omits log c <= proposed cutoff; here c <= exp(cutoff).
    // A retained or omitted computed c is within coefficient_error of its true
    // value, so each omitted true coefficient is at most cutoff*(1 + error).
    long double cutoff = -1;
    long double omitted_coefficient_upper = 0, omitted_height_upper = 0;
    const long double proposed_cutoff = std::log(original_allowance) +
      std::log(static_cast<long double>(sd)) - std::log(4.0L) -
      std::log(static_cast<long double>(count)) - std::log(phi_zero);
    if (std::isfinite(proposed_cutoff)) {
      const long double threshold = std::exp(proposed_cutoff);
      if (threshold > 0 && std::isnormal(threshold)) {
        const long double upper = round_up(threshold * round_up(1 + coefficient_error));
        const long double product = upper * round_up(phi_zero);
        const long double height = round_up(product) / sd;
        if (std::isnormal(product) && height > 0 && std::isnormal(height)) {
          cutoff = threshold;
          omitted_coefficient_upper = upper;
          omitted_height_upper = round_up(height);
        }
      }
    }
    // The double at or below the cutoff: c <= it exactly when c <= cutoff.
    const double cutoff_double = cutoff < 0 ? -1.0 :
      (static_cast<long double>(static_cast<double>(cutoff)) <= cutoff ? static_cast<double>(cutoff) :
        std::nextafter(static_cast<double>(cutoff), 0.0));
    constexpr std::uint32_t omitted_bin = std::numeric_limits<std::uint32_t>::max();
    if (count >= omitted_bin) return false;
    std::size_t omitted = 0, positive = 0, underflow = 0;
    double largest = 0;
    double retained_sum = 0;
    double minimum = std::numeric_limits<double>::infinity();
    double maximum = -std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < count; ++i) {
      if (!std::isfinite(mean[i]) || !(coefficient[i] >= 0) || !std::isfinite(coefficient[i])) return false;
      if (coefficient[i] == 0) ++underflow;
      if (coefficient[i] <= cutoff_double) {
        ++omitted;
        continue;
      }
      ++positive;
      retained_sum += coefficient[i];
      largest = std::max(largest, coefficient[i]);
      minimum = std::min(minimum, mean[i]);
      maximum = std::max(maximum, mean[i]);
    }
    // An underflowed coefficient is positive; only the cutoff may remove it.
    if (underflow > 0 && !(underflow_bound <= omitted_coefficient_upper)) return false;
    const long double omission_error = omitted == 0 ? 0.0L :
      round_up(static_cast<long double>(omitted) * omitted_height_upper);
    const long double omission_mass = omitted == 0 ? 0.0L :
      round_up(static_cast<long double>(omitted) * omitted_coefficient_upper);
    if (!std::isfinite(omission_error) || !std::isfinite(omission_mass) ||
        !(omission_error < original_allowance)) return false;
    if (positive == 0 && omitted > 0) {
      SelNormMixtureCompression empty;
      empty.sd = sd;
      empty.input_components = count;
      empty.absolute_error = omission_error;
      empty.input_omission_mass = omission_mass;
      *out = std::move(empty);
      *scale = 0;
      return true;
    }
    if (positive < 8 || !(largest > 0) || !std::isnormal(largest)) return false;
    maximum_absolute_error = original_allowance - omission_error;
    const long double log_scale = std::log(static_cast<long double>(largest));
    // Weights c / largest only schedule the bin width through their total;
    // the moments below carry the error bound.
    const double inverse_largest = 1.0 / largest;
    const long double total_mass = static_cast<long double>(retained_sum * inverse_largest);
    // In units of the double epsilon, as the original exponent charge: the
    // coefficient's own error and the roundings of the reciprocal of
    // `largest` and of the product. The scale is the exact double that
    // multiplies every weight back.
    const long double weight_error = coefficient_error + epsilon_double;
    const long double weight_cost = weight_error / epsilon_double;
    if (!(total_mass > 0) || !std::isfinite(total_mass)) return false;
    const long double log_half_width = (std::log(maximum_absolute_error) + std::log(static_cast<long double>(sd)) -
      log_scale - std::log(total_mass) - std::log(2 * eighth_constant)) / 8;
    const long double width = 2 * static_cast<long double>(sd) * std::exp(log_half_width);
    if (!(width > 0) || !std::isfinite(width)) return false;
    const long double last_bin = std::floor((static_cast<long double>(maximum) - minimum) / width);
    if (!std::isfinite(last_bin) || last_bin < 0 ||
        last_bin >= static_cast<long double>(positive / 2)) return false;
    const std::size_t bin_count = static_cast<std::size_t>(last_bin) + 1;
    std::vector<Bin<double>> &bins = reuse.bins;
    bins.assign(bin_count, Bin<double>());
    std::vector<std::uint32_t> &component_bin = reuse.component_bin;
    component_bin.assign(count, omitted_bin);
    // Positions, centers and offsets in double (a rounded position at the end
    // of the span stays in the last bin). Consecutive retained components of
    // one bin form a run whose moments are summed (eight at a time where the
    // CPU allows) and added to the bin: the same terms in another order,
    // within the same bound.
    const double width_double = static_cast<double>(width);
    const double inverse_width = 1.0 / width_double, inverse_sd = 1.0 / sd;
    const double end_position = static_cast<double>(bin_count);
    for (std::size_t i = 0; i < count; ++i) {
      if (coefficient[i] <= cutoff_double) continue;
      const double position = (mean[i] - minimum) * inverse_width;
      if (!(position >= 0) || !std::isfinite(position)) return false;
      component_bin[i] = position >= end_position ? static_cast<std::uint32_t>(bin_count - 1) :
        static_cast<std::uint32_t>(position);
    }
#if SELNORM_TAIL_HAS_AVX2
    // Up to 1024 bins keep eight-lane partial sums per bin (120 doubles each).
    const bool wide = selnorm_tail::avx512_available();
    const bool lanes = wide && bin_count <= 1024;
    if (lanes) {
      reuse.lanes.resize(120 * bin_count);
      for (std::size_t index = 0; index < bin_count; ++index) {
        double *own = reuse.lanes.data() + 120 * index;
        std::fill(own, own + 104, 0.0);
        std::fill(own + 104, own + 112, std::numeric_limits<double>::infinity());
        std::fill(own + 112, own + 120, -std::numeric_limits<double>::infinity());
      }
    }
#endif
    for (std::size_t i = 0; i < count;) {
      const std::uint32_t index = component_bin[i];
      if (index == omitted_bin) {
        ++i;
        continue;
      }
      std::size_t j = i + 1;
      while (j < count && component_bin[j] == index) ++j;
      Bin<double> &bin = bins[index];
      if (bin.count == 0) {
        bin.center = minimum + (static_cast<double>(index) + 0.5) * width_double;
        if (!std::isfinite(bin.center)) return false;
        bin.minimum = bin.maximum = mean[i];
      }
#if SELNORM_TAIL_HAS_AVX2
      bool done;
      if (lanes) {
        done = linear_run_avx512_lanes(mean, coefficient, i, j, inverse_largest, inverse_sd,
          bin.center, reuse.lanes.data() + 120 * static_cast<std::size_t>(index));
        bin.count += j - i;
      } else {
        done = wide ?
          linear_run_avx512(mean, coefficient, i, j, inverse_largest, inverse_sd, bin) :
          linear_run_scalar(mean, coefficient, i, j, inverse_largest, inverse_sd, bin);
      }
#else
      const bool done = linear_run_scalar(mean, coefficient, i, j, inverse_largest, inverse_sd, bin);
#endif
      if (!done) return false;
      i = j;
    }
#if SELNORM_TAIL_HAS_AVX2
    if (lanes) linear_bins_reduce(bins, reuse.lanes.data());
#endif
    LinearCharges charges;
    charges.coefficient_error = weight_error;
    charges.polynomial_point = polynomial_point;
    charges.exact_point = exact_point;
    SelNormMixtureCompression &plan = reuse.plan;
    std::vector<std::size_t> &bin_group = reuse.bin_group;
    if (!bins_to_plan<double>(bins, bin_count, count, positive, log_scale, weight_cost, sd, omitted,
        omission_error, omission_mass, original_allowance, maximum_absolute_error, &charges,
        plan, bin_group)) return false;
    plan.source_index.resize(positive);
    std::vector<std::size_t> &next = reuse.next;
    next.resize(plan.groups.size());
    for (std::size_t group = 0; group < plan.groups.size(); ++group) next[group] = plan.groups[group].source_begin;
    for (std::size_t i = 0; i < count; ++i) {
      if (component_bin[i] != omitted_bin) plan.source_index[next[bin_group[component_bin[i]]]++] = i;
    }
    // The previous output's buffers serve the next row.
    std::swap(*out, plan);
    *scale = largest;
    return true;
  } catch (std::bad_alloc const &) {
    return false;
  }
}

enum class SelNormGaussianMomentPoint { polynomial, omitted, exact };

// t uses the same emitted center and physical SD as the caller's Gaussian.
// On polynomial, multiply the returned SCALED polynomial by
// exp(plan.log_scale)*Normal(y|group.mean,plan.sd), then apply original SE/weight.
// On exact, core uses original components in group.source_begin/source_count.
// Both polynomial and omitted are covered by group.scaled_error*exp(log_scale).
inline SelNormGaussianMomentPoint selnorm_gaussian_moment_point(
    SelNormGaussianMomentGroup const &group, long double t,
    long double *value)
{
  if (value == nullptr || !std::isfinite(t) || group.source_count == 1) return SelNormGaussianMomentPoint::exact;
  long double distance = 0;
  if (t < group.minimum_offset) distance = group.minimum_offset - t;
  else if (t > group.maximum_offset) distance = t - group.maximum_offset;
  if (group.omit_all || distance > group.tail_radius) {
    *value = 0;
    return SelNormGaussianMomentPoint::omitted;
  }
  if (group.constant) {
    // The planner proved every original mean equal. Keep the tail decision
    // above and the same double/long-double coefficient choice as Horner.
    const double x = static_cast<double>(t);
    const bool ordinary = group.double_safe && std::isfinite(x) &&
      (x == 0 ? t == 0 : std::isnormal(x));
    *value = ordinary ? static_cast<long double>(group.coefficient[0]) : group.coefficient_long[0];
    return SelNormGaussianMomentPoint::polynomial;
  }
  if (group.double_safe) {
    const double x = static_cast<double>(t);
    bool safe = std::isfinite(x) && (x == 0 ? t == 0 : std::isnormal(x));
    double result = group.coefficient[7];
    for (int k = 6; k >= 0 && safe; --k) {
      const double previous = result;
      const double product = previous * x;
      safe = std::isfinite(product) && (product == 0 ? previous == 0 || x == 0 : std::isnormal(product));
      if (!safe) break;
      result = product + group.coefficient[k];
      safe = std::isfinite(result) && (result == 0 ?
        product == 0 && group.coefficient[k] == 0 : std::isnormal(result));
    }
    if (safe && result > 0) {
      *value = result;
      return SelNormGaussianMomentPoint::polynomial;
    }
  }
  long double result = group.coefficient_long[7];
  for (int k = 6; k >= 0; --k) {
    const long double product = result * t;
    if (!selnorm_mixture_compression_detail::normal_or_zero(product) ||
        (product == 0 && result != 0 && t != 0)) return SelNormGaussianMomentPoint::exact;
    result = product + group.coefficient_long[k];
    if (!selnorm_mixture_compression_detail::normal_or_zero(result) ||
        (result == 0 && (product != 0 || group.coefficient_long[k] != 0))) {
      return SelNormGaussianMomentPoint::exact;
    }
  }
  if (!(result > 0) || !std::isfinite(result)) return SelNormGaussianMomentPoint::exact;
  *value = result;
  return SelNormGaussianMomentPoint::polynomial;
}

#endif
