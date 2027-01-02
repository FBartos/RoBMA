#pragma once
// One estimate of a selection model with its estimate-level effect integrated out.
#include "selection_types.h"

namespace rm {
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Selected estimate averaged over its estimate-level effect
//'
//' Used by `drmselrepeat` and `.selection_repetitions()`.
//'
//' @section Model and estimand of one integrated repetition:
//' In signed coordinates let \eqn{T\sim N(m,h)} be the true effect of the estimate and
//' \eqn{X\mid T\sim N(T,v)} its candidate outcome. Publication conditions on \eqn{T}, so the density
//' of the published \eqn{x} is \eqn{\varphi_v(x-T)w(x)/A(T)} with \eqn{A(T)=E[w(X)\mid T]} from
//' `eval_active_row()`. Return
//' \deqn{\log\int\frac{\varphi_v(x-t)w(x)}{A(t)}\varphi_h(t-m)\,dt.}
//'
//' @section Derivation:
//' 1. Let \eqn{S=h+v}. The two normal densities factor into \eqn{\varphi_S(x-m)} and the law of \eqn{T} given
//'    \eqn{x} before selection, with mean \eqn{c=m+h(x-m)/S} and variance \eqn{r^2=hv/S}. Hence the target is
//'    \deqn{\log\varphi_S(x-m)+\log w(x)+\log E_{T\sim N(c,r^2)}[1/A(T)].}
//'    Exempt rows and constant weights have \eqn{A=w}, and the last two terms cancel.
//' 2. \eqn{(\log A)''=[\operatorname{Var}(X\mid T,\text{published})/v-1]/v\ge-1/v}. With \eqn{T=c+rz} the log integrand
//'    \eqn{-z^2/2-\log A(c+rz)} has second derivative at most \eqn{-1+r^2/v=-v/S<0}, so it is log concave.
//' 3. The trapezoidal rule with step 1/4 sums outward from the largest of unit steps from \eqn{z=0}. By log concavity the terms decline
//'    geometrically once they decline, which bounds the omitted tail by that of the last ratio.
//'
//' @section What must not change:
//' The average is of \eqn{1/A}, not of \eqn{A}. Publication conditions on the estimate-level effect. Thresholds use the
//' sampling SE.
//'
//' @section Decisions:
//' `2026-12-31-weights-repeat-estimate-effects`
//'
//' @section Checks:
//' `tests/testthat/test-selection-weights.R`
//'
//' @param x,m Signed outcome and mean without the estimate-level effect.
//' @param h,v Variance of the estimate-level effect and sampling variance.
//' @param se Sampling SE of the thresholds.
//' @param observed Weight of the observed bin.
//' @param ac Cuts and adjacent weights after merging.
//' @param eligible Whether publication depends on the row.
//' @return Log density of one repetition.
//' @noRd
inline double selected_repetition(double x, double m, double h, double v, double se, double observed,
                                  const sel::ActiveCuts& ac, bool eligible) {
  const double infinity = std::numeric_limits<double>::infinity();
  const double total = h + v, residual = x - m;
  const double base = -.5 * (std::log(6.283185307179586477 * total) + residual * residual / total);
  // Without sampling variance the outcome is its mean, and its weight is the normalizer.
  if (!eligible || ac.n_cuts == 0 || v == 0.) return base;
  if (!(observed > 0.)) return -infinity;
  const double sd = std::sqrt(v), center = m + residual * (h / total), width = sd * std::sqrt(h / total);
  auto log_mass = [&](double t) {
    const double mass = sel::eval_active_row(t, se, sd, ac);
    return mass > 1e-300 ? std::log(mass) : sel::log_eval_active_row(t, se, sd, ac);
  };
  if (width == 0.) return base + std::log(observed) - log_mass(center);
  auto exponent = [&](double z) { return -.5 * z * z - log_mass(center + width * z); };
  double mode = 0., origin = exponent(0.);
  for (int side = -1; side <= 1; side += 2) {
    for (double next = exponent(mode + side); next > origin; next = exponent(mode + side)) {
      mode += side;
      origin = next;
    }
  }
  constexpr double step = .25;
  double sum = 1.;
  for (int side = -1; side <= 1; side += 2) {
    double last = 1.;
    for (int k = 1; ; ++k) {
      const double term = std::exp(exponent(mode + side * step * k) - origin);
      sum += term;
      if (!std::isfinite(sum)) return std::numeric_limits<double>::quiet_NaN();
      if (term < last && term * term <= 1e-12 * sum * (last - term)) break;
      last = term;
    }
  }
  return base + std::log(observed) + origin + std::log(sum * step) - .91893853320467274178;
}
} // namespace rm
