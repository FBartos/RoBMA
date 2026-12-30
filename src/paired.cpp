// Adaptive integration of a paired count likelihood. Each estimate has
// one midpoint, shared across arms, and at most one standard Normal effect.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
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
  double y[2], n[2], log_n[2], weight, mean, scale, a, b, constant;
  double inv_b2;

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
        s.logp -= weight*(y[j]*sp_neg + (n[j]-y[j])*sp_pos);
        g = weight*(y[j]*q - (n[j]-y[j])*p);
        h = weight*n[j]*p*q;
      } else {
        eta += log_n[j];
        const double rate = std::exp(eta);
        s.logp += weight*(y[j]*eta-rate);
        g = weight*(y[j]-rate);
        h = weight*rate;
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

  double integrate(const RuleView* rules, int n_rules) const {
    double x = fixed ? a : binomial ?
      std::log(a + weight*(y[0]+y[1])) - std::log(b+weight*(n[0]-y[0]+n[1]-y[1])) : a;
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
    const double y_sum = weight * (y[0] + y[1]);
    const double wy0 = weight * y[0], wy1 = weight * y[1];
    const double wnmy0 = weight * (n[0] - y[0]), wnmy1 = weight * (n[1] - y[1]);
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
          const double c_z = constant + w + wy0 * e0 + wy1 * e1;
          const double rate_coef = weight * (std::exp(e0) + std::exp(e1));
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
            lp -= wy0 * softplus(-eta0) + wnmy0 * softplus(eta0)
                + wy1 * softplus(-eta1) + wnmy1 * softplus(eta1);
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
}

// Call boundary uses validated rectangular doubles. Refuse a misshapen
// evaluation before dereferencing any input vector.
extern "C" SEXP rm_pair_scores(SEXP mean, SEXP sd, SEXP data, SEXP prior, SEXP rules) {
  if (TYPEOF(mean)!=REALSXP || !Rf_isMatrix(mean) || TYPEOF(sd)!=REALSXP || !Rf_isMatrix(sd)
      || Rf_nrows(mean)!=Rf_nrows(sd) || Rf_ncols(mean)!=Rf_ncols(sd) ||
      TYPEOF(data)!=REALSXP || !Rf_isMatrix(data) || Rf_ncols(data)!=5 ||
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
    const double n0 = d[j+2*cols], n1 = d[j+3*cols];
    Pair model{p[0]==1.,p[1]==1.,{d[j],d[j+cols]}, {n0,n1},
               {p[0]==1. ? 0. : std::log(n0), p[0]==1. ? 0. : std::log(n1)},
               d[j+4*cols], 0.,0.,p[2],p[3],p[4],
               (! (p[1]==1.) && !(p[0]==1.)) ? 1./(p[3]*p[3]) : 0.};
    for (int k=0;k<2;++k) {
      double y=model.y[k], n=model.n[k];
      double value = -std::lgamma(y+1.);
      if (model.binomial) value += std::lgamma(n+1.)-std::lgamma(n-y+1.);
      model.constant += model.weight*value;
    }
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
extern "C" SEXP rm_reconstruct_sampling(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_selection_snapshot(SEXP);
extern "C" SEXP rm_selection_cache(SEXP, SEXP);
extern "C" SEXP rm_projection(SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_projection_batch(SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP rm_project(SEXP, SEXP);
extern "C" SEXP rm_selection(SEXP, SEXP, SEXP);
extern "C" SEXP rm_mv_terms(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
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
static const R_CallMethodDef routines[] = {
  {"rm_selection_batch", reinterpret_cast<DL_FUNC>(&rm_selection_batch), 4},
  {"rm_selection_eval_block", reinterpret_cast<DL_FUNC>(&rm_selection_eval_block), 3},
  {"rm_reconstruct_retained", reinterpret_cast<DL_FUNC>(&rm_reconstruct_retained), 5},
  {"rm_reconstruct_sampling", reinterpret_cast<DL_FUNC>(&rm_reconstruct_sampling), 10},
  {"rm_selection_snapshot", reinterpret_cast<DL_FUNC>(&rm_selection_snapshot), 1},
  {"rm_selection_cache", reinterpret_cast<DL_FUNC>(&rm_selection_cache), 2},
  {"rm_projection", reinterpret_cast<DL_FUNC>(&rm_projection), 4},
  {"rm_projection_batch", reinterpret_cast<DL_FUNC>(&rm_projection_batch), 4},
  {"rm_project", reinterpret_cast<DL_FUNC>(&rm_project), 2},
  {"rm_selection", reinterpret_cast<DL_FUNC>(&rm_selection), 3},
  {"rm_pair_scores", reinterpret_cast<DL_FUNC>(&rm_pair_scores), 5},
  {"rm_mv_terms", reinterpret_cast<DL_FUNC>(&rm_mv_terms), 9},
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
