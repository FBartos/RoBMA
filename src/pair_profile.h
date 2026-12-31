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
  // A proper prior with polynomial tails gives a likelihood that is not log concave.
  // Smaller increases of the slope are errors of the spline.
  bool concave() const {
    const double* rate = knot + 2 * m;
    for (int i = 1; i < m; ++i) if (rate[i] > rate[i - 1] + 1e-5 * (1. + std::abs(rate[i]))) return false;
    return true;
  }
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
// Gauss-Legendre panels inside the intervals of the knots, for an integrand with several modes.
// See `pair_profile_integral()` for the derivation.
inline double pair_profile_panels(const PairProfile& profile, double mean, double sd) {
  static constexpr double node[4] = {.1834346424956498, .5255324099163290, .7966664774136267, .9602898564975363};
  static constexpr double weight[4] = {.3626837833783620, .3137066458778873, .2223810344533745, .1012285362903763};
  const double *knot = profile.knot, *value = knot + profile.m, infinity = std::numeric_limits<double>::infinity();
  double slope, curvature;
  const auto exponent = [&](double d) {
    const double z = (d - mean) / sd;
    return profile.evaluate(d, slope, curvature) - .5 * z * z;
  };
  double largest = exponent(mean);
  int top = 0;
  for (int i = 0; i < profile.m; ++i) {
    const double z = (knot[i] - mean) / sd;
    largest = std::max(largest, value[i] - .5 * z * z);
    if (value[i] > value[top]) top = i;
  }
  // Both factors decline outside this range, and beyond `reach` the normal density alone is negligible.
  const double reach = std::sqrt(2. * (std::max(0., value[top] - largest) + 45.));
  const double lower = mean + sd * std::max(-reach, std::min(0., (knot[top] - mean) / sd) - 10.);
  const double upper = mean + sd * std::min(reach, std::max(0., (knot[top] - mean) / sd) + 10.);
  double sum = 0.;
  int next = static_cast<int>(std::upper_bound(knot, knot + profile.m, lower) - knot);
  for (double left = lower; left < upper; ++next) {
    const double right = next < profile.m ? std::min(knot[next], upper) : upper;
    const double nearest = std::min(std::max(mean, left), right), z = (nearest - mean) / sd;
    const double top_value = std::max(profile.evaluate(left, slope, curvature), profile.evaluate(right, slope, curvature));
    // The spline rises by little inside an interval whose ends are far below the largest exponent.
    if (top_value - .5 * z * z > largest - 60.) {
      double bend = 0.;
      for (const double d : {left + 1e-9 * (right - left), right - 1e-9 * (right - left)}) {
        profile.evaluate(d, slope, curvature);
        bend = std::max(bend, std::abs(curvature));
      }
      const double local = std::sqrt(1. / (sd * sd) + bend);
      const int panels = 1 + static_cast<int>(std::min(1e5, (right - left) * local));
      const double half = .5 * (right - left) / panels;
      for (int p = 0; p < panels; ++p) {
        const double middle = left + (2 * p + 1) * half;
        for (int k = 0; k < 4; ++k) {
          sum += half * weight[k] * (std::exp(exponent(middle - half * node[k]) - largest) + std::exp(exponent(middle + half * node[k]) - largest));
        }
      }
    }
    left = right;
  }
  return sum > 0. ? largest + std::log(sum / sd) - .91893853320467274178 : -infinity;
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
//' 1. If \eqn{l} is log concave, so is the integrand. Find its mode \eqn{m} by Newton steps inside
//'    a bracket of the root of the derivative and set \eqn{v^{-2}=u^{-2}-l''(m)}.
//' 2. Substitute \eqn{d=m+vt}. With normal probabilities \eqn{P_k} at the
//'    nodes \eqn{t_k} the integral is
//'    \deqn{\frac{v}{u}\sum_kP_k\exp\left[l(m+vt_k)+\frac{t_k^2}{2}-\frac{(m+vt_k-c)^2}{2u^2}\right].}
//' 3. Larger rules follow while successive values differ. At \eqn{u=0} return \eqn{l(c)}.
//' 4. A midpoint prior with polynomial tails makes \eqn{l} not log concave, and the
//'    integrand can have one mode near \eqn{c} and one near the maximum of \eqn{l}. Then, and if the rules
//'    of step 3 still differ, `pair_profile_panels()` integrates between the knots. In each panel, no wider than
//'    \eqn{(u^{-2}+|l''|)^{-1/2}} (up to 100,001 panels per interval), it uses eight Gauss-Legendre nodes. It
//'    covers \eqn{c} and the maximum of \eqn{l} with \eqn{10u} on both sides, outside of which both factors
//'    decline, but not more than \eqn{u\sqrt{2(l_{\max}-e+45)}} around \eqn{c}, where \eqn{e} is the largest
//'    exponent at \eqn{c} and the knots. Beyond this the integrand is below \eqn{e^{-45}} of its maximum.
//'    An interval is skipped if the larger value of \eqn{l} at its ends and the normal exponent at its
//'    point nearest to \eqn{c} add up to less than \eqn{e-60}.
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
  if (!profile.concave()) return pair_profile_panels(profile, mean, sd);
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
  if (std::abs(value - previous) < 1e-5) return value;
  previous = value;
  value = pair_profile_average(profile, mean, sd, d, width, gh105);
  return std::abs(value - previous) < 1e-5 ? value : pair_profile_panels(profile, mean, sd);
}
} // namespace rm
