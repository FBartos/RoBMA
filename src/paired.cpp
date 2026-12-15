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
struct Pair {
  bool binomial, fixed;
  double y[2], n[2], weight, mean, scale, a, b, constant;

  State evaluate(double x, double z) const {
    // x is logit(p) or log(rate), z the standard Normal deviation.
    State s{constant,0.,0.,0.,0.,0.};
    if (!fixed) {
      if (binomial) {
        double p = std::exp(-softplus(-x)), q = std::exp(-softplus(x));
        s.logp -= a*softplus(-x) + b*softplus(x);
        s.gx = a*q - b*p;
        s.hxx = (a+b)*p*q;
      } else {
        const double u = (x-a)/b;
        s.logp -= .5*u*u;
        s.gx = -u/b;
        s.hxx = 1./(b*b);
      }
    } else s.hxx = 1.;
    if (scale > 0) {
      s.logp -= .5*(z*z + log2pi);
      s.gz = -z;
    }
    s.hzz = 1.;
    for (int j=0; j<2; ++j) {
      double sign = j == 0 ? .5 : -.5;
      double eta = x + sign*(mean+scale*z);
      double slope = sign*scale;
      double g, h;
      if (binomial) {
        double p = std::exp(-softplus(-eta)), q = std::exp(-softplus(eta));
        s.logp -= weight*(y[j]*softplus(-eta) + (n[j]-y[j])*softplus(eta));
        g = weight*(y[j]*q - (n[j]-y[j])*p);
        h = weight*n[j]*p*q;
      } else {
        eta += std::log(n[j]);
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

  double integrate(SEXP rules) const {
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
    double prev = NA_REAL;
    for (int k=0;k<Rf_length(rules);++k) {
      SEXP rule = VECTOR_ELT(rules,k);
      int m = Rf_nrows(rule);
      const double *node = REAL(rule), *offset = node+m;
      double sum = R_NegInf;
      for (int j=0;j<(scale>0 ? m : 1);++j) {
        double dz = scale>0 ? node[j]/rz : 0.;
        double w = scale>0 ? offset[j] : 0.;
        for (int i=0;i<(fixed ? 1 : m);++i) {
          double dx = fixed ? 0. : (node[i]-cross*dz)/rx;
          double v = evaluate(x+dx,z+dz).logp + w + (fixed ? 0. : offset[i]);
          sum = logsum(sum,v);
        }
      }
      double result = sum - std::log(rx) - std::log(rz);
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
  for (int k=0;k<Rf_length(rules);++k) {
    SEXP rule = VECTOR_ELT(rules,k);
    if (TYPEOF(rule)!=REALSXP || !Rf_isMatrix(rule) || Rf_ncols(rule)!=2 || Rf_nrows(rule)<1)
      Rf_error("Invalid quadrature rule.");
  }
  int rows=Rf_nrows(mean), cols=Rf_ncols(mean);
  SEXP ans=PROTECT(Rf_allocMatrix(REALSXP,rows,cols));
  const double *p=REAL(prior), *d=REAL(data);
  for (int j=0;j<cols;++j) {
    Pair model{p[0]==1.,p[1]==1.,{d[j],d[j+cols]}, {d[j+2*cols],d[j+3*cols]},d[j+4*cols],
               0.,0.,p[2],p[3],p[4]};
    for (int k=0;k<2;++k) {
      double y=model.y[k], n=model.n[k];
      double value = -std::lgamma(y+1.);
      if (model.binomial) value += std::lgamma(n+1.)-std::lgamma(n-y+1.);
      model.constant += model.weight*value;
    }
    for (int i=0;i<rows;++i) {
      if (i%256==0) R_CheckUserInterrupt();
      R_xlen_t t=static_cast<R_xlen_t>(rows)*j+i;
      model.mean=REAL(mean)[t]; model.scale=REAL(sd)[t];
      REAL(ans)[t]=model.integrate(rules);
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
extern "C" SEXP rm_project(SEXP, SEXP);
extern "C" SEXP rm_selection(SEXP, SEXP, SEXP);
static const R_CallMethodDef routines[] = {
  {"rm_selection_batch", reinterpret_cast<DL_FUNC>(&rm_selection_batch), 4},
  {"rm_selection_eval_block", reinterpret_cast<DL_FUNC>(&rm_selection_eval_block), 3},
  {"rm_reconstruct_retained", reinterpret_cast<DL_FUNC>(&rm_reconstruct_retained), 5},
  {"rm_reconstruct_sampling", reinterpret_cast<DL_FUNC>(&rm_reconstruct_sampling), 10},
  {"rm_selection_snapshot", reinterpret_cast<DL_FUNC>(&rm_selection_snapshot), 1},
  {"rm_selection_cache", reinterpret_cast<DL_FUNC>(&rm_selection_cache), 2},
  {"rm_projection", reinterpret_cast<DL_FUNC>(&rm_projection), 4},
  {"rm_project", reinterpret_cast<DL_FUNC>(&rm_project), 2},
  {"rm_selection", reinterpret_cast<DL_FUNC>(&rm_selection), 3},
  {"rm_pair_scores", reinterpret_cast<DL_FUNC>(&rm_pair_scores), 5},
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
