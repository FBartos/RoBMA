// Adaptive integration of a paired count likelihood. Each estimate has
// one midpoint, shared across arms, and at most one standard Normal effect.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include "pair_profile.h"
#include <cmath>
#include <algorithm>
#include <limits>

namespace {
constexpr double log2pi = 1.83787706640934548356;
double softplus(double x) {
  return std::max(0.,x) + std::log1p(std::exp(-std::abs(x)));
}
double logsum(double x, double y) {
  if (x == R_NegInf) return y;
  if (y == R_NegInf) return x;
  return std::max(x,y) + std::log1p(std::exp(-std::abs(x-y)));
}
struct State {
  double logp, gx, gz, hxx, hxz, hzz;
};
struct RuleView {
  int m;
  const double* node;
  const double* offset;
};
struct Pair {
  bool binomial, fixed;
  double y[2], n[2], log_n[2], mean, scale, a, b, constant;
  double inv_b2;

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Log integrand for a pair of arms
  //'
  //' Compute the gradient and negative Hessian used to place the quadrature nodes.
  //'
  //' @section Model and estimand of the local count integrand:
  //' Given `mean` \eqn{m} and `scale` \eqn{s}, set \eqn{d=m+sz},
  //' \eqn{z\sim N(0,1)}. For a common midpoint \eqn{x} independent of \eqn{z},
  //' let \eqn{\eta_j=x+c_j d} with \eqn{c_1=1/2,c_2=-1/2}. Given these,
  //' the two arms have independent binomial or Poisson masses \eqn{f_j} as in
  //' `.pair_log_rows()`. Evaluate
  //' \deqn{H=\log p(x)+\log\varphi(z)+\sum_j\log f_j,}
  //' omitting prior terms for fixed dimensions.
  //'
  //' @section Derivation:
  //' 1. For a beta midpoint probability \eqn{p=\mathrm{logit}^{-1}(x)},
  //'    \eqn{dp/dx=p(1-p)}. Thus the log density in \eqn{x} is
  //'    \eqn{a\log p+b\log(1-p)-\log B(a,b)}. Its score and negative
  //'    second derivative are \eqn{a(1-p)-bp} and \eqn{(a+b)p(1-p)}.
  //'    A normal log rate contributes \eqn{-u^2/2-\log(b\sqrt{2\pi})}
  //'    with \eqn{u=(x-a)/b}, score \eqn{-u/b} and curvature \eqn{1/b^2}.
  //'    A free deviation contributes \eqn{-(z^2+\log(2\pi))/2}, score
  //'    \eqn{-z} and curvature one.
  //' 2. `softplus` evaluates \eqn{S(t)=\log(1+e^t)} by factoring out
  //'    \eqn{\exp(\max(0,t))}. For binomial \eqn{p_j=\mathrm{logit}^{-1}(\eta_j)},
  //'    the variable log mass is \eqn{-y_j S(-\eta_j)-(n_j-y_j)S(\eta_j)}.
  //'    Differentiate to obtain `g` \eqn{=y_j-n_j p_j} and `h`
  //'    \eqn{=n_j p_j(1-p_j)}. For Poisson \eqn{t_j=\eta_j+\log n_j}
  //'    the term \eqn{y_j t_j-e^{t_j}} gives \eqn{g=y_j-e^{t_j}, h=e^{t_j}}.
  //' 3. With \eqn{v=(1,c_js)^\top}, the chain rule adds \eqn{gv} to
  //'    `gx,gz` and \eqn{hvv^\top} to `hxx,hxz,hzz` on free coordinates.
  //'
  //' @section What must not change:
  //' `constant` already contains the prior normalizer and the count
  //' constants. Unit curvature on a fixed axis merely pads the solve.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `maths/checks/sampling-graph.wl` and `tests/testthat/test-maths-sampling-graph.R`
  //' @noRd
  State evaluate(double x, double z) const {
    // x is logit(p) or log(rate), z the standard Normal deviation.
    State s{constant,0.,0.,0.,0.,0.};
    if (!fixed) {
      if (binomial) {
        const double sp_neg = softplus(-x), sp_pos = softplus(x);
        const double p = std::exp(-sp_neg), q = std::exp(-sp_pos);
        s.logp -= a*sp_neg + b*sp_pos;
        s.gx = a*q - b*p;
        s.hxx = (a+b)*p*q;
      } else {
        const double u = (x-a)/b;
        s.logp -= .5*u*u;
        s.gx = -u/b;
        s.hxx = inv_b2;
      }
    } else s.hxx = 1.;
    if (scale > 0) {
      s.logp -= .5*(z*z + log2pi);
      s.gz = -z;
    }
    s.hzz = 1.;
    const double theta = mean + scale*z;
    for (int j=0; j<2; ++j) {
      const double sign = j == 0 ? .5 : -.5;
      double eta = x + sign*theta;
      const double slope = sign*scale;
      double g, h;
      if (binomial) {
        const double sp_neg = softplus(-eta), sp_pos = softplus(eta);
        const double p = std::exp(-sp_neg), q = std::exp(-sp_pos);
        s.logp -= y[j]*sp_neg + (n[j]-y[j])*sp_pos;
        g = y[j]*q - (n[j]-y[j])*p;
        h = n[j]*p*q;
      } else {
        eta += log_n[j];
        const double rate = std::exp(eta);
        s.logp += y[j]*eta-rate;
        g = y[j]-rate;
        h = rate;
      }
      if (!fixed) {
        s.gx += g;
        s.hxx += h;
        s.hxz += h*slope;
      }
      s.gz += g*slope;
      s.hzz += h*slope*slope;
    }
    return s;
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Adaptive integration of the pair
  //'
  //' Average over the free coordinates in `Pair::evaluate()`.
  //'
  //' @section Model and estimand of the adaptive count score:
  //' For the log integrand \eqn{H} of the shared midpoint and standard normal
  //' deviation the target is \eqn{\log\int e^{H(u)}\,du}. A point midpoint
  //' and a zero within SD each remove one axis.
  //'
  //' @section Derivation:
  //' 1. Near a trial center \eqn{c}, approximate \eqn{H(c+\delta)} by
  //'    \eqn{H(c)+g^\top\delta-\delta^\top R^\top R\delta/2}, with
  //'    \eqn{g=\nabla H(c)}, \eqn{R^\top R=-\nabla^2 H(c)}. The upper
  //'    triangle of \eqn{R} is `rx,cross,rz`. Solve
  //'    \eqn{R^\top R\delta=g} and backtrack until the increase suffices.
  //' 2. Substitute \eqn{u=c+R^{-1}t}. Thus `dz` is \eqn{t_z/r_z} and
  //'    `xi` is \eqn{c_x+(t_x-\mathrm{cross}\,dz)/r_x}. The log absolute
  //'    Jacobian is \eqn{-\log r_x-\log r_z}, the negative of `log_scale_norm`.
  //' 3. For product nodes with normal probabilities \eqn{P_j}, `offset`
  //'    contributes \eqn{\log P_j-\log\varphi(t_j)} per free axis.
  //'    `logsum` accumulates by factoring out the larger exponential, giving
  //' \deqn{\log\sum_t\exp\left(H(c+R^{-1}t)+\sum_j\mathrm{offset}(t_j)\right)-\log|\det R|.}
  //' 4. In the Poisson sum factor \eqn{e^x} out of both rates, leaving
  //'    `rate_coef` \eqn{=\sum_j n_j e^{c_j d}} with arm signs \eqn{c_j=\pm1/2}.
  //'    Accept successive log results differing by less than \eqn{2\,10^{-6}},
  //'    or signal nonconvergence with a missing value.
  //'
  //' @section What must not change:
  //' Use the actual log integrand at each node. Curvature only sets the grid.
  //' With both axes fixed return the log mass directly.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `maths/checks/sampling-graph.wl` and `tests/testthat/test-maths-sampling-graph.R`
  //' @noRd
  double integrate(const RuleView* rules, int n_rules) const {
    double x = fixed ? a : binomial ?
      std::log(a + y[0]+y[1]) - std::log(b + n[0]-y[0]+n[1]-y[1]) : a;
    double z = 0;
    State s = evaluate(x,z);
    if (!std::isfinite(s.logp)) return NA_REAL;
    if (fixed && scale == 0) return s.logp;
    double rx=1, cross=0, rz=1;
    for (int step=0; step<80; ++step) {
      rx = std::sqrt(s.hxx);
      cross = s.hxz/rx;
      rz = std::sqrt(s.hzz-cross*cross);
      if (!(rx>0 && rz>0)) return NA_REAL;
      const double dz = (s.gz - cross*s.gx/rx)/(rz*rz);
      const double dx = (s.gx/rx - cross*dz)/rx;
      const double change = dx*s.gx + dz*s.gz;
      // Near the mode, a positive Newton decrement can be smaller than
      // rounding in the two log likelihoods. A line search can then repeat
      // a zero-length step forever. The mode only centers the quadrature;
      // its separate successive-rule check below remains mandatory.
      const double roundoff = 32 * std::numeric_limits<double>::epsilon() *
        (1 + std::abs(s.logp) + std::abs(constant));
      if (change >= 0 && change <= roundoff) break;
      if (step==79 || !std::isfinite(change)) return NA_REAL;
      double f = 1.;
      State next = evaluate(x+dx,z+dz);
      while (!std::isfinite(next.logp) || next.logp < s.logp + .0001*f*change) {
        f *= .5;
        if (f < 1e-12) return NA_REAL;
        next = evaluate(x+f*dx,z+f*dz);
      }
      s = next;
      x += f*dx;
      z += f*dz;
    }
    const double inv_rx = 1.0 / rx;
    const double inv_rz = 1.0 / rz;
    const double log_scale_norm = std::log(rx) + std::log(rz);
    const double y_sum = y[0] + y[1];
    const double rest0 = n[0] - y[0], rest1 = n[1] - y[1];
    const double inv_b = (!fixed && !binomial) ? (1.0 / b) : 0.0;
    double prev = NA_REAL;
    for (int k=0; k<n_rules; ++k) {
      const int m = rules[k].m;
      const double *node = rules[k].node, *offset = rules[k].offset;
      double sum = R_NegInf;
      const int nj = (scale > 0) ? m : 1;
      const int ni = fixed ? 1 : m;
      for (int j=0; j<nj; ++j) {
        const double dz = (scale > 0) ? (node[j] * inv_rz) : 0.;
        const double zj = z + dz;
        const double w = (scale > 0) ? (offset[j] - 0.5 * (zj * zj + log2pi)) : 0.;
        const double half_th = 0.5 * (mean + scale * zj);
        const double x_shift = x - cross * dz * inv_rx;
        if (!binomial) {
          // Poisson: factor exp(xi) out of both arms (only 1 exp per i!)
          const double e0 = log_n[0] + half_th;
          const double e1 = log_n[1] - half_th;
          const double c_z = constant + w + y[0] * e0 + y[1] * e1;
          const double rate_coef = std::exp(e0) + std::exp(e1);
          for (int i=0; i<ni; ++i) {
            const double xi = fixed ? x : (x_shift + node[i] * inv_rx);
            double lp = c_z + y_sum * xi - rate_coef * std::exp(xi);
            if (!fixed) {
              const double u = (xi - a) * inv_b;
              lp += offset[i] - 0.5 * u * u;
            }
            sum = logsum(sum, lp);
          }
        } else {
          const double c_z = constant + w;
          for (int i=0; i<ni; ++i) {
            const double xi = fixed ? x : (x_shift + node[i] * inv_rx);
            double lp = c_z;
            if (!fixed) lp += offset[i] - a * softplus(-xi) - b * softplus(xi);
            const double eta0 = xi + half_th;
            const double eta1 = xi - half_th;
            lp -= y[0] * softplus(-eta0) + rest0 * softplus(eta0)
                + y[1] * softplus(-eta1) + rest1 * softplus(eta1);
            sum = logsum(sum, lp);
          }
        }
      }
      const double result = sum - log_scale_norm;
      if (k>0 && std::abs(result-prev) < 2e-6) return result;
      prev = result;
    }
    return NA_REAL;
  }
};

// Counts, totals or exposures, midpoint prior and its log normalizer.
Pair make_pair(bool binomial, bool fixed, double y0, double y1, double n0, double n1,
                      double a, double b, double constant) {
  Pair model{binomial, fixed, {y0,y1}, {n0,n1},
             {binomial ? 0. : std::log(n0), binomial ? 0. : std::log(n1)},
             0.,0.,a,b,constant, !fixed && !binomial ? 1./(b*b) : 0.};
  for (int k=0;k<2;++k) {
    const double y=model.y[k], n=model.n[k];
    model.constant -= std::lgamma(y+1.);
    if (binomial) model.constant += std::lgamma(n+1.)-std::lgamma(n-y+1.);
  }
  return model;
}
}

// Call boundary uses validated rectangular doubles. Refuse a misshapen
// evaluation before dereferencing any input vector.
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Draw by estimate matrix of paired scores
//'
//' Supply normalized constants to `Pair::integrate()` for `.pair_marginal()`.
//'
//' @section Model and estimand of the native paired score matrix:
//' At each `mean` and `sd` return the log prior expectation of the product
//' of both arm masses for one entry of the pair.
//'
//' @section Derivation:
//' 1. For two binomial arms the log count constant is
//'    \eqn{\sum_j\log{n_j\choose y_j}}. For two Poisson arms it is
//'    \eqn{-\sum_j\log(y_j!)}. Use \eqn{\log(k!)=\log\Gamma(k+1)}.
//' 2. Add this once per pair to `prior`'s log normalizer. Pass each draw's
//'    location and within SD to the same pair with the supplied `rules`.
//'
//' @section What must not change:
//' Rows index draws, columns index pairs. No continuity correction enters.
//' `.pair_marginal()` multiplies the score by the likelihood weight.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' `tests/testthat/test-maths-sampling-graph.R`
//' @noRd
extern "C" SEXP rm_pair_scores(SEXP mean, SEXP sd, SEXP data, SEXP prior, SEXP rules) {
  if (TYPEOF(mean)!=REALSXP || !Rf_isMatrix(mean) || TYPEOF(sd)!=REALSXP || !Rf_isMatrix(sd)
      || Rf_nrows(mean)!=Rf_nrows(sd) || Rf_ncols(mean)!=Rf_ncols(sd) ||
      TYPEOF(data)!=REALSXP || !Rf_isMatrix(data) || Rf_ncols(data)!=4 ||
      Rf_nrows(data)!=Rf_ncols(mean) || TYPEOF(prior)!=REALSXP || XLENGTH(prior)!=5 ||
      TYPEOF(rules)!=VECSXP || Rf_length(rules)<2) Rf_error("Invalid count score inputs.");
  const int n_rules = Rf_length(rules);
  RuleView rule_views[16];
  if (n_rules > 16) Rf_error("Too many quadrature rules.");
  for (int k=0;k<n_rules;++k) {
    SEXP rule = VECTOR_ELT(rules,k);
    if (TYPEOF(rule)!=REALSXP || !Rf_isMatrix(rule) || Rf_ncols(rule)!=2 || Rf_nrows(rule)<1)
      Rf_error("Invalid quadrature rule.");
    const int m = Rf_nrows(rule);
    rule_views[k] = RuleView{m, REAL(rule), REAL(rule) + m};
  }
  int rows=Rf_nrows(mean), cols=Rf_ncols(mean);
  SEXP ans=PROTECT(Rf_allocMatrix(REALSXP,rows,cols));
  const double *p=REAL(prior), *d=REAL(data);
  const double *mean_p=REAL(mean), *sd_p=REAL(sd);
  double *ans_p=REAL(ans);
  for (int j=0;j<cols;++j) {
    Pair model = make_pair(p[0]==1., p[1]==1., d[j], d[j+cols], d[j+2*cols], d[j+3*cols], p[2], p[3], p[4]);
    for (int i=0;i<rows;++i) {
      if (i%256==0) R_CheckUserInterrupt();
      R_xlen_t t=static_cast<R_xlen_t>(rows)*j+i;
      model.mean=mean_p[t]; model.scale=sd_p[t];
      ans_p[t]=model.integrate(rule_views, n_rules);
    }
  }
  UNPROTECT(1);
  return ans;
}

#include "surrogate.h"
extern "C" SEXP rm_selection_batch(SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_selection_eval_block(SEXP, SEXP, SEXP);
extern "C" SEXP rm_reconstruct_retained(SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_effect_basis(SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_reconstruct_sampling(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_selection_snapshot(SEXP);
extern "C" SEXP rm_selection_cache(SEXP, SEXP);
extern "C" SEXP rm_projection(SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_projection_batch(SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_project(SEXP, SEXP);
extern "C" SEXP rm_selection(SEXP, SEXP, SEXP);
extern "C" SEXP rm_selected_repetitions(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_mv_terms(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_effect_locations(SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_tree_work(SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_jeffreys(SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_jeffreys_cov(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_mv_gls_geometry(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_mv_vif(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_selection_step(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_mv_cond_moments(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_mixture_intervals(SEXP, SEXP, SEXP);
extern "C" SEXP rm_normal_selection_loglik(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_normal_selection_cond_loglik(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_mv_block_score(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_selected_mixture_quantiles(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_selected_chart_quantiles(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_z_slices(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_z_cluster(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_mv_gaussian_normal_eq(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_selected_joint_rng_block(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
// Averages of `.pair_profile()` curves for a matrix of means and SDs.
// See `pair_profile_integral()` for the model and derivation.
extern "C" SEXP rm_pair_profile_scores(SEXP mean, SEXP sd, SEXP profiles) {
  const int n = Rf_nrows(mean), k = Rf_ncols(mean);
  if (!Rf_isReal(mean) || !Rf_isReal(sd) || Rf_nrows(sd) != n || Rf_ncols(sd) != k || !Rf_isNewList(profiles) || Rf_length(profiles) != k) {
    Rf_error("Invalid pair profile input.");
  }
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, n, k));
  for (int j = 0; j < k; ++j) {
    SEXP values = VECTOR_ELT(profiles, j);
    if (!Rf_isReal(values) || Rf_length(values) < 6 || Rf_length(values) % 3) Rf_error("Invalid pair profile.");
    const rm::PairProfile profile{REAL(values), Rf_length(values) / 3};
    for (int i = 0; i < n; ++i) {
      const R_xlen_t at = i + static_cast<R_xlen_t>(n) * j;
      REAL(out)[at] = rm::pair_profile_integral(profile, REAL(mean)[at], REAL(sd)[at]);
    }
  }
  UNPROTECT(1);
  return out;
}

static const R_CallMethodDef routines[] = {
  {"rm_selection_batch", reinterpret_cast<DL_FUNC>(&rm_selection_batch), 4},
  {"rm_selection_eval_block", reinterpret_cast<DL_FUNC>(&rm_selection_eval_block), 3},
  {"rm_reconstruct_retained", reinterpret_cast<DL_FUNC>(&rm_reconstruct_retained), 5},
  {"rm_effect_basis", reinterpret_cast<DL_FUNC>(&rm_effect_basis), 4},
  {"rm_reconstruct_sampling", reinterpret_cast<DL_FUNC>(&rm_reconstruct_sampling), 10},
  {"rm_selection_snapshot", reinterpret_cast<DL_FUNC>(&rm_selection_snapshot), 1},
  {"rm_selection_cache", reinterpret_cast<DL_FUNC>(&rm_selection_cache), 2},
  {"rm_projection", reinterpret_cast<DL_FUNC>(&rm_projection), 4},
  {"rm_projection_batch", reinterpret_cast<DL_FUNC>(&rm_projection_batch), 4},
  {"rm_project", reinterpret_cast<DL_FUNC>(&rm_project), 2},
  {"rm_selection", reinterpret_cast<DL_FUNC>(&rm_selection), 3},
  {"rm_pair_scores", reinterpret_cast<DL_FUNC>(&rm_pair_scores), 5},
  {"rm_pair_profile_scores", reinterpret_cast<DL_FUNC>(&rm_pair_profile_scores), 3},
  {"rm_selected_repetitions", reinterpret_cast<DL_FUNC>(&rm_selected_repetitions), 8},
  {"rm_mv_terms", reinterpret_cast<DL_FUNC>(&rm_mv_terms), 9},
  {"rm_effect_locations", reinterpret_cast<DL_FUNC>(&rm_effect_locations), 5},
  {"rm_tree_work", reinterpret_cast<DL_FUNC>(&rm_tree_work), 4},
  {"rm_jeffreys", reinterpret_cast<DL_FUNC>(&rm_jeffreys), 4},
  {"rm_jeffreys_cov", reinterpret_cast<DL_FUNC>(&rm_jeffreys_cov), 6},
  {"rm_mv_gls_geometry", reinterpret_cast<DL_FUNC>(&rm_mv_gls_geometry), 12},
  {"rm_mv_vif", reinterpret_cast<DL_FUNC>(&rm_mv_vif), 9},
  {"rm_selection_step", reinterpret_cast<DL_FUNC>(&rm_selection_step), 6},
  {"rm_mv_cond_moments", reinterpret_cast<DL_FUNC>(&rm_mv_cond_moments), 8},
  {"rm_mixture_intervals", reinterpret_cast<DL_FUNC>(&rm_mixture_intervals), 3},
  {"rm_normal_selection_loglik", reinterpret_cast<DL_FUNC>(&rm_normal_selection_loglik), 10},
  {"rm_normal_selection_cond_loglik", reinterpret_cast<DL_FUNC>(&rm_normal_selection_cond_loglik), 14},
  {"rm_mv_block_score", reinterpret_cast<DL_FUNC>(&rm_mv_block_score), 7},
  {"rm_selected_mixture_quantiles", reinterpret_cast<DL_FUNC>(&rm_selected_mixture_quantiles), 10},
  {"rm_selected_chart_quantiles", reinterpret_cast<DL_FUNC>(&rm_selected_chart_quantiles), 8},
  {"rm_z_slices", reinterpret_cast<DL_FUNC>(&rm_z_slices), 6},
  {"rm_z_cluster", reinterpret_cast<DL_FUNC>(&rm_z_cluster), 10},
  {"rm_mv_gaussian_normal_eq", reinterpret_cast<DL_FUNC>(&rm_mv_gaussian_normal_eq), 8},
  {"rm_selected_joint_rng_block", reinterpret_cast<DL_FUNC>(&rm_selected_joint_rng_block), 10},
  {nullptr, nullptr, 0}
};
extern "C" void attribute_visible R_init_RoBMA(DllInfo *dll) {
  auto getter = reinterpret_cast<bt_get_api_v2_fn>(R_GetCCallable("BayesTools", "bt_get_api_v2"));
  const bt_api_v2* api = getter ? getter() : nullptr;
  bt_error_v1 err{};
  if (bt_validate_api_v2(api, static_cast<uint32_t>(sizeof(bt_api_v2)), &err) != BT_OK) {
    Rf_error("%s", err.message[0] ? err.message : "BayesTools C ABI v2 mismatch.");
  }
  bt_proposal_hook_v2 hook9{};
  hook9.struct_size = static_cast<uint32_t>(sizeof(bt_proposal_hook_v2));
  hook9.user_data = nullptr;
  hook9.expected_n_parents = 9;
  hook9.evaluate_proposal = &rm_eval_selection_proposal;
  bt_proposal_hook_v2 hook12 = hook9;
  hook12.expected_n_parents = 12;
  if (api->register_proposal_hook("RoBMA", "drmselected", &hook9, &err) != BT_OK) {
    Rf_error("%s", err.message[0] ? err.message : "Failed to register drmselected proposal hook.");
  }
  if (api->register_proposal_hook("RoBMA", "drmconditioned", &hook12, &err) != BT_OK) {
    api->unregister_proposal_hooks("RoBMA", nullptr);
    Rf_error("%s", err.message[0] ? err.message : "Failed to register drmconditioned proposal hook.");
  }
  rm::bt_api = api;
  R_registerRoutines(dll, nullptr, routines, nullptr, nullptr);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}

extern "C" void attribute_visible R_unload_RoBMA(DllInfo * /*dll*/) {
  if (rm::bt_api && rm::bt_api->unregister_proposal_hooks) {
    rm::bt_api->unregister_proposal_hooks("RoBMA", nullptr);
  }
  rm::bt_api = nullptr;
}
