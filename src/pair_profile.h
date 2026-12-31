#pragma once
// The likelihood of a pair of counts as a function of its log ratio.
#include "hermite.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace rm {
// Piecewise cubic with the values and slopes at the knots. Outside it declines with the
// logarithm of the distance, the slowest decline that a proper midpoint prior gives.
// A pair with only events in one arm and none in the other rises to a finite limit,
// so the likelihood never increases beyond the last knot.
struct PairProfile {
  const double* knot;
  int m;
  double evaluate(double d, double& slope, double& curvature) const {
    const double *value = knot + m, *rate = value + m;
    if (d <= knot[0] || d >= knot[m - 1]) {
      const int end = d <= knot[0] ? 0 : m - 1;
      const double scale = .5 * (knot[m - 1] - knot[0]), ratio = 1. + std::abs(d - knot[end]) / scale;
      const double decline = end ? std::min(rate[end], 0.) : std::max(rate[end], 0.);
      slope = decline / ratio;
      curvature = std::abs(decline) / (scale * ratio * ratio);
      return value[end] - std::abs(decline) * scale * std::log(ratio);
    }
    const int i = static_cast<int>(std::upper_bound(knot, knot + m, d) - knot) - 1;
    const double h = knot[i + 1] - knot[i], t = d - knot[i], secant = (value[i + 1] - value[i]) / h;
    const double c = (3 * secant - 2 * rate[i] - rate[i + 1]) / h, e = (rate[i] + rate[i + 1] - 2 * secant) / (h * h);
    slope = rate[i] + t * (2 * c + 3 * t * e);
    curvature = 2 * c + 6 * t * e;
    return value[i] + t * (rate[i] + t * (c + t * e));
  }
};
template <std::size_t M>
double pair_profile_average(const PairProfile& profile, double mean, double sd, double mode, double width, const double (&rule)[M][2]) {
  double exponent[M], largest = -std::numeric_limits<double>::infinity(), slope, curvature;
  for (std::size_t k = 0; k < M; ++k) {
    const double t = rule[k][0], d = mode + width * t, z = (d - mean) / sd;
    exponent[k] = profile.evaluate(d, slope, curvature) + .5 * (t * t - z * z);
    largest = std::max(largest, exponent[k]);
  }
  double sum = 0.;
  for (std::size_t k = 0; k < M; ++k) sum += rule[k][1] * std::exp(exponent[k] - largest);
  return largest + std::log(sum * width / sd);
}
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Normal average of a pair likelihood profile
//'
//' Integrates the estimate-level effect for `drmpairs` and `.pair_log_rows()`.
//'
//' @section Model and estimand of the profile average:
//' For the profile \eqn{l} of `.pair_profile()`, mean \eqn{c} and SD \eqn{u} return
//' \deqn{\log\int\exp[l(d)]\,N(d;c,u^2)\,dd.}
//'
//' @section Derivation:
//' 1. The integrand is log concave if the midpoint prior is. Find its mode \eqn{m} by Newton steps inside
//'    a bracket of the root of the derivative and set \eqn{v^{-2}=u^{-2}-l''(m)}.
//' 2. Substitute \eqn{d=m+vt}. With normal probabilities \eqn{P_k} at the
//'    nodes \eqn{t_k} the integral is
//'    \deqn{\frac{v}{u}\sum_kP_k\exp\left[l(m+vt_k)+\frac{t_k^2}{2}-\frac{(m+vt_k-c)^2}{2u^2}\right].}
//' 3. Larger rules follow while successive values differ. At \eqn{u=0} return \eqn{l(c)}.
//'
//' @section What must not change:
//' The result is the unpowered likelihood of one repetition.
//'
//' @section Decisions:
//' `2026-12-31-weights-repeat-estimate-effects`
//'
//' @section Checks:
//' `tests/testthat/test-count-weights.R`
//' @noRd
inline double pair_profile_integral(const PairProfile& profile, double mean, double sd) {
  double slope, curvature;
  if (sd == 0.) return profile.evaluate(mean, slope, curvature);
  // Keep the root of the derivative of the log integrand bracketed.
  double lower = -std::numeric_limits<double>::infinity(), upper = std::numeric_limits<double>::infinity(), d = mean, width = sd;
  const double precision = 1. / (sd * sd);
  for (int step = 0; step < 100; ++step) {
    profile.evaluate(d, slope, curvature);
    const double gradient = slope - (d - mean) * precision;
    width = 1. / std::sqrt(precision + std::max(0., -curvature));
    if (gradient > 0.) lower = d; else upper = d;
    double next = d + gradient * width * width;
    if (!(next > lower && next < upper)) {
      if (!std::isfinite(lower) || !std::isfinite(upper)) break;
      next = .5 * (lower + upper);
    }
    const double change = std::abs(next - d);
    d = next;
    if (change < .01 * width) break;
  }
  profile.evaluate(d, slope, curvature);
  width = 1. / std::sqrt(precision + std::max(0., -curvature));
  double previous = pair_profile_average(profile, mean, sd, d, width, gh15), value = pair_profile_average(profile, mean, sd, d, width, gh25);
  if (std::abs(value - previous) < 1e-5) return value;
  previous = value;
  value = pair_profile_average(profile, mean, sd, d, width, gh41);
  if (std::abs(value - previous) < 1e-5) return value;
  previous = value;
  value = pair_profile_average(profile, mean, sd, d, width, gh67);
  return std::abs(value - previous) < 1e-4 ? value : pair_profile_average(profile, mean, sd, d, width, gh105);
}
} // namespace rm
