// JAGS distributions, vector functions, RoBMA module, and BayesTools proposal hook.
#include "selection_exchange.h"
#include "thread_cache.h"
#include "tiled_matrix.h"
#include "jeffreys.h"
#include "hermite.h"
#include "pair_profile.h"
#include "selection_repeat.h"
#include <array>
#include <unordered_map>

#include <function/VectorFunction.h>
#include <distribution/VectorDist.h>
#include <module/Module.h>
#include <BayesTools_cpp20.hpp>
#ifndef R_NO_REMAP
#define R_NO_REMAP
#endif
#include <Rinternals.h>

using namespace rm::sel;

namespace {
class Selected final: public jags::VectorDist {
public:
  explicit Selected(bool conditioned=false)
      : VectorDist(conditioned ? "drmconditioned" : "drmselected",
                   conditioned ? static_cast<unsigned int>(arg_idx(SelectionArg::kCountConditioned))
                               : static_cast<unsigned int>(arg_idx(SelectionArg::kCountUnconditioned))) {}
  bool isSupportFixed(std::vector<bool> const&) const override { return true; }
  bool checkParameterLength(const Index& len) const override {
    return SelectionArgs::check_lengths(len);
  }
  bool checkParameterValue(const Args& p, const Index& len) const override {
    return SelectionArgs::check_values(p, len);
  }
  unsigned long length(const Index& len) const override {
    return len[arg_idx(SelectionArg::kMean)];
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' The selected JAGS observation block
  //'
  //' `Event::logpdf()` scores the observed vector written by `.selection_graph()`.
  //'
  //' @section Model and estimand of the selected JAGS observation block:
  //' Given parameters and retained effects, let \eqn{Y=m+e+u} with independent
  //' \eqn{e\sim N(0,V)}, \eqn{u\sim N(0,K)} and \eqn{S=V+K}. Let \eqn{H}
  //' multiply eligible row weights or the weights of the smallest p-values
  //' in each publication group as in `Event::observed()`. Write \eqn{Z(a,C)=E_{N(a,C)}H(Y)}.
  //' With sampling integrated the density is \eqn{\phi_S(y-m)H(y)/Z(m,S)}.
  //' With sampling retained, tilt the conditional law given \eqn{e} by
  //' \eqn{H(y)/Z(m+e,K)} and keep the population law of \eqn{e}.
  //' Return the log factor at `x` and the supplied graph coordinates.
  //'
  //' @section Derivation:
  //' 1. Factor the unselected joint law into the marginal of \eqn{Y} and
  //'    \eqn{e\mid y\sim N(VS^{-1}(y-m),V-VS^{-1}V)}.
  //' 2. In `drmconditioned`, `Event::sampling_error()` transforms independent
  //'    graph innovations into \eqn{e_0,u_0} with covariances \eqn{V,K}.
  //'    Gaussian regression then gives the conditional error
  //' \deqn{e=e_0+VS^{-1}(y-m-e_0-u_0).}
  //'    Their normal priors already enter the graph. `Event::evaluate()`
  //'    fixes candidates with \eqn{K_{ii}=0} at \eqn{y_i} and reuses their
  //'    eligible bins. If all rows are fixed, positive weights cancel and
  //'    the node returns the Gaussian log density.
  //' 3. Use \eqn{(a,C)=(m+e,K)} for retained sampling. With sampling integrated,
  //'    `drmselected` uses \eqn{(m,S)} via a cached rank-one, nested or dense
  //'    calculation. The log factor is
  //' \deqn{-\tfrac12[n\log(2\pi)+\log|S|+(y-m)^\top S^{-1}(y-m)]+\log H(y)-\log Z(a,C).}
  //'
  //' @section What must not change:
  //' Exempt rows stay in the Gaussian. Best uses rank even for nonmonotone weights.
  //' Keep the reciprocal normalizer inside the expectation.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-selection-grouped.R`
  //' * `tests/testthat/test-maths-selection.R`
  //' @noRd
  double logDensity(const double *x, jags::PDFType, const Args& p, const Index& len) const override {
    const SelectionArgs sa = SelectionArgs::from_args(p);
    const Event event{static_cast<int>(len[arg_idx(SelectionArg::kMean)]),
                      static_cast<int>(len[arg_idx(SelectionArg::kWeights)]), sa};
    return event.logpdf(x, sa);
  }
  void randomSample(double*,const Args&,const Index&,jags::RNG*) const override {
    throw std::logic_error("drmselected requires observed outcomes");
  }
  void support(double* lo,double* hi,const Args&,const Index& len) const override {
    std::fill(lo,lo+len[0],-infinity);
    std::fill(hi,hi+len[0],infinity);
  }
};

class Project final: public jags::VectorFunction {
public:
  Project(): VectorFunction("rmproject",2) {}
  bool checkParameterLength(const Index& len) const override {
    return len.size()==2 && len[1]>0 && len[0]==len[1]*len[1];
  }
  unsigned long length(const Index& len,const Args&) const override { return len[1]; }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' A Gaussian random effect
  //'
  //' Maps the standard normal coordinates in `.random_graph()` to correlated effects.
  //'
  //' @section Model and estimand of a Gaussian random effect:
  //' For a covariance \eqn{S} and independent standard normal coordinates
  //' \eqn{z}, `rmproject` returns a draw \eqn{u\sim N(0,S)} for the random graph.
  //'
  //' @section Derivation:
  //' `Gaussian::transform()` applies the lower factor of \eqn{S} in
  //' \eqn{u=Lz}, giving \eqn{E[u]=0} and \eqn{E[uu^\top]=LL^\top=S}.
  //'
  //' @section What must not change:
  //' Allow singular covariance. The prior is on `arg[1]`, so no change of
  //' density or Jacobian is needed.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-mv-fastpaths.R`
  //' @noRd
  void evaluate(double *value,const Args& arg,const Index& len) const override {
    Vec out=Gaussian(int(len[1]),arg[0],true).transform(arg[1]);
    std::copy(out.begin(),out.end(),value);
  }
};

// Packed lower-triangular Cholesky of S = sum_{q=0}^{M-1} w[q] * K_q
// (singular-safe, matching Gaussian(..., singular = true) identically).
// Separating factor computation (rmchol) from application (rmapply) lets JAGS's
// DAG cache L across innovation updates without re-factorizing.
class BlockChol final: public jags::VectorFunction {
  static unsigned long dim_of(const Index& len) {
    if (len.size() != 2 || len[0] == 0 || len[1] == 0 || (len[1] % len[0]) != 0) return 0;
    const unsigned long mm = len[1] / len[0];
    const unsigned long m = static_cast<unsigned long>(std::llround(std::sqrt(static_cast<double>(mm))));
    return (m > 0 && m * m == mm) ? m : 0;
  }
public:
  BlockChol(): VectorFunction("rmchol", 2) {}
  bool checkParameterLength(const Index& len) const override { return dim_of(len) > 0; }
  unsigned long length(const Index& len, const Args&) const override {
    const unsigned long m = dim_of(len);
    return m * (m + 1) / 2;
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' The retained covariance factor
  //'
  //' Factors the retained kernels of `.selection_graph()` for reuse across innovations.
  //'
  //' @section Model and estimand of the retained covariance factor:
  //' In the selection graph the covariance of a retained Gaussian source
  //' before row scaling is \eqn{S=\sum_q w_q K_q}. `rmchol` returns a packed
  //' lower triangle \eqn{L} with \eqn{LL^\top=S} for `ApplyChol::evaluate()`.
  //'
  //' @section Derivation:
  //' 1. Accumulate `wq` times each column-major kernel `Kq` in lower rows.
  //' 2. Solving \eqn{S_{ij}=\sum_{k\le j}L_{ik}L_{jk}} for \eqn{i\ge j} gives
  //' \deqn{z=S_{ij}-\sum_{k<j}L_{ik}L_{jk},\qquad L_{jj}=\sqrt{z}\ (i=j),\qquad L_{ij}=z/L_{jj}\ (i>j,\ L_{jj}>0).}
  //' 3. At a zero pivot the remaining conditional covariances must vanish by
  //'    positive semidefiniteness. Use a zero column there, testing `z` on
  //'    the scale of the original marginal SD product.
  //'
  //' @section What must not change:
  //' A zero conditional variance is a deterministic constraint. Do not add a ridge.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-mv-fastpaths.R`
  //' @noRd
  void evaluate(double *value, const Args& arg, const Index& len) const override {
    const int M = static_cast<int>(len[0]);
    const int m = static_cast<int>(dim_of(len));
    const std::size_t mm = static_cast<std::size_t>(m) * static_cast<std::size_t>(m);
    const double* w = arg[0];
    const double* K = arg[1];
    double diag_stack[64];
    Vec diag_heap;
    double* diag_s = (m <= 64) ? diag_stack : (diag_heap.resize(m), diag_heap.data());

    const int packed = m * (m + 1) / 2;
    std::fill(value, value + packed, 0.0);
    for (int q = 0; q < M; ++q) {
      const double wq = w[q];
      if (wq == 0.0) continue;
      const double* Kq = K + static_cast<std::size_t>(q) * mm;
      for (int i = 0; i < m; ++i) {
        double* row = value + (i * (i + 1)) / 2;
        for (int j = 0; j <= i; ++j) {
          row[j] += wq * Kq[i + m * j];
        }
      }
    }
    for (int i = 0; i < m; ++i) diag_s[i] = value[(i * (i + 1)) / 2 + i];

    const double eps = std::numeric_limits<double>::epsilon();
    for (int i = 0; i < m; ++i) {
      double* row_i = value + (i * (i + 1)) / 2;
      for (int j = 0; j <= i; ++j) {
        const double* row_j = value + (j * (j + 1)) / 2;
        double z = row_i[j];
        for (int k = 0; k < j; ++k) z -= row_i[k] * row_j[k];
        if (j == i) {
          const double tol = 64.0 * m * eps * diag_s[i];
          if (std::abs(z) <= tol) row_i[i] = 0.0;
          else if (!(z > 0.0)) throw std::domain_error("Singular Gaussian sampling block");
          else row_i[i] = std::sqrt(z);
        } else {
          const double ljj = row_j[j];
          if (ljj > 0.0) row_i[j] = z / ljj;
          else if (std::abs(z) > 64.0 * m * eps * std::sqrt(std::max(0.0, diag_s[i] * diag_s[j]))) {
            throw std::domain_error("Inconsistent zero conditional variance");
          } else {
            row_i[j] = 0.0;
          }
        }
      }
    }
  }
};

class ApplyChol final: public jags::VectorFunction {
public:
  ApplyChol(): VectorFunction("rmapply", 2) {}
  bool checkParameterLength(const Index& len) const override {
    return len.size() == 2 && len[1] > 0 && len[0] == len[1] * (len[1] + 1) / 2;
  }
  unsigned long length(const Index& len, const Args&) const override { return len[1]; }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' The retained Gaussian innovation
  //'
  //' Applies a packed factor to one set of innovations in `.selection_graph()`.
  //'
  //' @section Model and estimand of the retained Gaussian innovation:
  //' Given packed factor \eqn{L}, `rmapply` returns \eqn{Lz}. For raw
  //' \eqn{z\sim N(0,I)} this has covariance \eqn{LL^\top}. For dependent
  //' groups, the coefficient factor acts on already correlated rows.
  //'
  //' @section Derivation:
  //' 1. Row \eqn{i} begins at zero-based offset \eqn{i(i+1)/2}, so `acc` is
  //'    \eqn{\sum_{j=0}^i L_{ij}z_j}.
  //' 2. Apply \eqn{L_G} to columns of an independent standard normal matrix
  //'    \eqn{A}, then \eqn{L_C} to each resulting row. Independence gives
  //'    the row covariance before external scaling.
  //' \deqn{B=L_G A L_C^\top,\qquad \operatorname{Cov}(B_{g,\cdot},B_{h,\cdot})=(L_G L_G^\top)_{gh} L_C L_C^\top.}
  //'
  //' @section What must not change:
  //' Keep the factor order of `BlockChol::evaluate()`. Only raw innovations
  //' carry independent standard normal priors.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-mv-fastpaths.R`
  //' @noRd
  void evaluate(double *value, const Args& arg, const Index& len) const override {
    const int m = static_cast<int>(len[1]);
    const double* L = arg[0];
    const double* z = arg[1];
    for (int i = 0; i < m; ++i) {
      const double* row = L + (i * (i + 1)) / 2;
      double acc = 0.0;
      for (int j = 0; j <= i; ++j) acc += row[j] * z[j];
      value[i] = acc;
    }
  }
};

inline std::uint64_t dbl_bits(double x) {
  std::uint64_t b = 0;
  std::memcpy(&b, &x, sizeof(b));
  return b;
}

struct UniSelSlot {
  double loc = 0.0;
  double prec = 0.0;
  double se = 0.0;
  std::uint64_t cut_sig = 0;
  int C = 0;
  std::uint16_t mask = 0;
  double cuts[15];
  double sf[15];
  double cdf_v[15];
  bool valid = false;
};

constexpr std::size_t kUniCacheMask = 16383u;

// Callers look the cache up once per density: thread_local access is a
// function call on Windows.
inline UniSelSlot* uni_sel_slots() {
  thread_local UniSelSlot slots[kUniCacheMask + 1u];
  return slots;
}

// Logarithm of a product of positive factors with one call to log() unless the
// product approaches the limits of doubles.
class LogProduct {
  double product_ = 1.0;
  double sum_ = 0.0;
  static bool moderate(double x) { return x > 1e-150 && x < 1e150; }
public:
  void add(double x) {
    if (!moderate(x)) {
      sum_ += std::log(x);
      return;
    }
    product_ *= x;
    if (!moderate(product_)) {
      sum_ += std::log(product_);
      product_ = 1.0;
    }
  }
  double value() const { return sum_ + std::log(product_); }
};

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The active step normalizer
//'
//' Integrates the changing steps of a single publication weight function.
//'
//' @section Model and estimand of the active step normalizer:
//' For the oriented outcome \eqn{X\sim N(\mathrm{loc},1/\mathrm{prec})}
//' and step weights `aw` ordered from high to low outcome, return
//' \eqn{Z=E[w(X)]} for `UniSelected::logDensity()`.
//'
//' @section Derivation:
//' 1. Equal neighbors merge. For descending active cuts `act` set
//'    \eqn{z_j=(\mathrm{se}\,c_j-\mathrm{loc})\sqrt{\mathrm{prec}}},
//'    \eqn{z_0=+\infty}, \eqn{z_{K+1}=-\infty}.
//' 2. Standardization cancels the normal scale in the integral. The result is
//' \deqn{Z=\sum_{j=0}^K \mathrm{aw}_j[\Phi(z_j)-\Phi(z_{j+1})].}
//' 3. Subtract survival probabilities `sf` in the right tail. At one cut
//'    take the lesser weight plus the difference times the probability of
//'    the heavier side. With no cuts return the common weight.
//'
//' @section What must not change:
//' The cutoff uses the sampling SE even when the candidate variance includes heterogeneity.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-mv-fastpaths.R`
//' @noRd
inline double uni_active_normalizer(double loc, double prec, double se, const double* cutoff,
                                    int C, std::uint64_t cut_sig, const int* act, int K,
                                    const double* aw, std::uint16_t need_mask, UniSelSlot* slots) {
  if (K == 0) return aw[0];
  if (C <= 15) {
    std::uint64_t h = cut_sig ^ (dbl_bits(loc) * 0x9e3779b97f4a7c15ULL);
    h ^= (dbl_bits(prec) * 0xbf58476d1ce4e5b9ULL);
    h ^= (dbl_bits(se) * 0x94d049bb133111ebULL);
    h ^= (h >> 30);
    h *= 0xbf58476d1ce4e5b9ULL;
    h ^= (h >> 27);
    UniSelSlot& s = slots[h & kUniCacheMask];
    bool hit = s.valid && s.C == C && s.cut_sig == cut_sig && s.loc == loc && s.prec == prec && s.se == se;
    if (hit) {
      for (int j = 0; j < C; ++j) {
        if (s.cuts[j] != cutoff[j]) { hit = false; break; }
      }
    }
    std::uint16_t missing;
    if (hit) {
      missing = static_cast<std::uint16_t>(need_mask & ~s.mask);
    } else {
      s.loc = loc;
      s.prec = prec;
      s.se = se;
      s.cut_sig = cut_sig;
      s.C = C;
      s.mask = 0;
      std::memcpy(s.cuts, cutoff, static_cast<std::size_t>(C) * sizeof(double));
      s.valid = true;
      missing = need_mask;
    }
    if (missing != 0u) {
      const double sd_inv = std::sqrt(prec);
      for (int t = 0; t < K; ++t) {
        const int c = act[t];
        const std::uint16_t bit = static_cast<std::uint16_t>(1u << c);
        if ((missing & bit) == 0u) continue;
        const double zc = (cutoff[c] * se - loc) * sd_inv;
        if (zc > 0.0) {
          const double sf_c = 0.5 * std::erfc(zc * kInvSqrt2);
          s.sf[c] = sf_c;
          s.cdf_v[c] = 1.0 - sf_c;
        } else {
          const double cdf_c = 0.5 * std::erfc(-zc * kInvSqrt2);
          s.cdf_v[c] = cdf_c;
          s.sf[c] = 1.0 - cdf_c;
        }
      }
      s.mask = static_cast<std::uint16_t>(s.mask | missing);
    }
    if (K == 1) {
      const int c0 = act[0];
      return aw[0] >= aw[1]
          ? aw[1] + (aw[0] - aw[1]) * s.sf[c0]
          : aw[0] + (aw[1] - aw[0]) * s.cdf_v[c0];
    }
    int prev = act[0];
    double Z = aw[0] * s.sf[prev];
    for (int t = 1; t < K; ++t) {
      const int c = act[t];
      const double p = (s.sf[c] < 0.5) ? (s.sf[c] - s.sf[prev]) : (s.cdf_v[prev] - s.cdf_v[c]);
      if (p > 0.0) Z += aw[t] * p;
      prev = c;
    }
    Z += aw[K] * s.cdf_v[prev];
    return Z;
  }
  const double sd_inv = std::sqrt(prec);
  if (K == 1) {
    const double zc = (loc - cutoff[act[0]] * se) * sd_inv;
    return aw[0] >= aw[1]
        ? aw[1] + (aw[0] - aw[1]) * cdf(zc)
        : aw[0] + (aw[1] - aw[0]) * cdf(-zc);
  }
  const double z0 = (cutoff[act[0]] * se - loc) * sd_inv;
  double sf_prev, cdf_prev;
  if (z0 > 0.0) { sf_prev = 0.5 * std::erfc(z0 * kInvSqrt2); cdf_prev = 1.0 - sf_prev; }
  else { cdf_prev = 0.5 * std::erfc(-z0 * kInvSqrt2); sf_prev = 1.0 - cdf_prev; }
  double Z = aw[0] * sf_prev;
  for (int t = 1; t < K; ++t) {
    const double zc = (cutoff[act[t]] * se - loc) * sd_inv;
    double sf_c, cdf_c;
    if (zc > 0.0) { sf_c = 0.5 * std::erfc(zc * kInvSqrt2); cdf_c = 1.0 - sf_c; }
    else { cdf_c = 0.5 * std::erfc(-zc * kInvSqrt2); sf_c = 1.0 - cdf_c; }
    const double p = (zc > 0.0) ? (sf_c - sf_prev) : (cdf_prev - cdf_c);
    if (p > 0.0) Z += aw[t] * p;
    sf_prev = sf_c;
    cdf_prev = cdf_c;
  }
  Z += aw[K] * cdf_prev;
  return Z;
}

// Native vector distribution for independent (or per-cluster) univariate
// selected-Normal observations. Replaces O(N * B) JAGS nodes (z, prob, dcat,
// truncated dnorm, or Poisson zeros trick) with one exact vectorized node.
class UniSelected final: public jags::VectorDist {
public:
  UniSelected(): VectorDist("drmunisel", 8) {}
  bool isSupportFixed(std::vector<bool> const&) const override { return true; }
  bool checkParameterLength(const Index& len) const override {
    return len.size() == 8 && len[0] > 0 && len[1] == len[0] && len[2] == len[0] &&
           len[3] >= 1 && len[4] == len[3] + 1 && len[5] == len[0] &&
           len[6] == len[0] && len[7] == len[0];
  }
  bool checkParameterValue(const Args& p, const Index& len) const override {
    const unsigned long M = len[0];
    const unsigned long C = len[3];
    const unsigned long B = len[4];
    const double* loc = p[0];
    const double* prec = p[1];
    const double* se = p[2];
    const double* cutoff = p[3];
    const double* w = p[4];
    const double* reg = p[5];
    const double* elig = p[6];
    const double* power = p[7];
    bool any_pos_w = false;
    for (unsigned long b = 0; b < B; ++b) {
      if (!std::isfinite(w[b]) || w[b] < 0.0) return false;
      if (w[b] > 0.0) any_pos_w = true;
    }
    if (!any_pos_w) return false;
    for (unsigned long j = 0; j < C; ++j) {
      if (!std::isfinite(cutoff[j])) return false;
      if (j > 0 && !(cutoff[j - 1] > cutoff[j])) return false;
    }
    for (unsigned long i = 0; i < M; ++i) {
      if (!std::isfinite(loc[i]) || !std::isfinite(prec[i]) || !(prec[i] > 0.0) ||
          !std::isfinite(se[i]) || !(se[i] > 0.0) || !std::isfinite(power[i]) || power[i] < 0.0 ||
          !std::isfinite(reg[i]) || !std::isfinite(elig[i])) {
        return false;
      }
    }
    return true;
  }
  unsigned long length(const Index& len) const override { return len[0]; }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' The independent selected JAGS rows
  //'
  //' Scores the observations in a `drmunisel` node at fixed graph parents.
  //'
  //' @section Model and estimand of the independent selected JAGS rows:
  //' `.observation_code()` and the independent product route of `.selection_graph()`
  //' sign outcomes and locations together, retaining unsigned SEs and observed
  //' bin indices. Given retained effects, row \eqn{i} has oriented outcome `x`,
  //' normal mean \eqn{m_i} (`loc`) and precision
  //' \eqn{p_i} (`prec`) before publication. With weight \eqn{h_i} and
  //' \eqn{Z_i=E[h_i(X_i)]}, return the log of the product of normalized
  //' densities raised to case powers \eqn{a_i} (`power`).
  //'
  //' @section Derivation:
  //' 1. The orientation has absolute Jacobian one. Standardizing the residual
  //'    `d` contributes \eqn{\sqrt{p_i}}. `reg` indexes `w` for the observed
  //'    bin. `uni_active_normalizer()` integrates the same steps.
  //' \deqn{\ell=\sum_i a_i\left[\tfrac12(\log p_i-\log(2\pi)-p_i d_i^2)+\log h_i(x_i)-\log Z_i\right].}
  //' 2. For exempt or constant steps the last two terms cancel. Skip zero
  //'    powers before taking logs. A zero observed weight gives zero likelihood
  //'    for an eligible row with positive power.
  //' 3. For unit powers `LogProduct` collects precision and normalizer products.
  //'    If a normalizer is tiny, sum log bin masses `lt` by subtracting their
  //'    maximum before exponentiating and adding it back after taking the log.
  //'
  //' @section What must not change:
  //' A power multiplies the whole contribution. Retained cluster effects enter
  //' `loc` and stay fixed during normalization.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-mv-fastpaths.R`
  //' * `tests/testthat/test-selection-target.R`
  //' * `tests/testthat/test-maths-native-selection.R`
  //' @noRd
  double logDensity(const double* x, jags::PDFType, const Args& p, const Index& len) const override {
    const int M = static_cast<int>(len[0]);
    const int C = static_cast<int>(len[3]);
    const int B = static_cast<int>(len[4]);
    const double* loc = p[0];
    const double* prec = p[1];
    const double* se = p[2];
    const double* cutoff = p[3];
    const double* w = p[4];
    const double* reg = p[5];
    const double* elig = p[6];
    const double* power = p[7];

    int act_s[16];
    double aw_s[17], log_w_s[17];
    std::vector<int> act_h;
    Vec aw_h, log_w_h;
    int* act = (C <= 16) ? act_s : (act_h.resize(static_cast<std::size_t>(C)), act_h.data());
    double* aw = (B <= 17) ? aw_s : (aw_h.resize(static_cast<std::size_t>(B)), aw_h.data());
    double* log_w = (B <= 17) ? log_w_s : (log_w_h.resize(static_cast<std::size_t>(B)), log_w_h.data());
    int K = 0;
    std::uint16_t need_mask = 0;
    aw[0] = w[0];
    log_w[0] = (w[0] > 0.0) ? std::log(w[0]) : -infinity;
    for (int j = 0; j < C; ++j) {
      log_w[j + 1] = (w[j + 1] > 0.0) ? std::log(w[j + 1]) : -infinity;
      if (w[j + 1] != aw[K]) {
        act[K] = j;
        if (C <= 15) need_mask = static_cast<std::uint16_t>(need_mask | (1u << j));
        aw[++K] = w[j + 1];
      }
    }
    const bool constant_w = (K == 0);
    std::uint64_t cut_sig = 1469598103934665603ULL;
    if (!constant_w) {
      for (int j = 0; j < C; ++j) {
        cut_sig ^= dbl_bits(cutoff[j]);
        cut_sig *= 1099511628211ULL;
      }
    }

    static const double log2pi = std::log(2.0 * pi);
    double total = 0.0;
    // Rows with unit power enter as products. Other powers would amplify the
    // rounding of a product and keep their own logarithms.
    LogProduct precisions, normalizers;
    UniSelSlot* const slots = constant_w ? nullptr : uni_sel_slots();
    for (int i = 0; i < M; ++i) {
      const double pw = power[i];
      if (pw == 0.0) continue;
      const bool unit = pw == 1.0;
      const double d = x[i] - loc[i];
      double ll = -0.5 * (log2pi + d * d * prec[i]);
      if (unit) precisions.add(prec[i]);
      else ll += 0.5 * std::log(prec[i]);
      if (elig[i] != 0.0 && !constant_w) {
        const int r = static_cast<int>(std::llround(reg[i])) - 1;
        if (r < 0 || r >= B) return -infinity;
        const double lwr = log_w[r];
        if (!std::isfinite(lwr)) return -infinity;
        const double Z = uni_active_normalizer(loc[i], prec[i], se[i], cutoff, C, cut_sig, act, K, aw, need_mask, slots);
        double log_Z;
        if (unit && Z > 1e-300) {
          normalizers.add(Z);
          log_Z = 0.0;
        } else if (Z > 1e-300) {
          log_Z = std::log(Z);
        } else {
          // Exact log-domain fallback under extreme tail underflow.
          const double sd_inv = std::sqrt(prec[i]);
          double max_lt = -infinity;
          double lt_stack[16];
          Vec lt_heap;
          double* lt = (B <= 16) ? lt_stack : (lt_heap.resize(static_cast<std::size_t>(B)), lt_heap.data());
          for (int b = 0; b < B; ++b) {
            if (!std::isfinite(log_w[b])) { lt[b] = -infinity; continue; }
            double lp;
            if (b == 0) {
              const double z0 = (cutoff[0] * se[i] - loc[i]) * sd_inv;
              lp = pnorm5(-z0, 0.0, 1.0, 1, 1);
            } else if (b == C) {
              const double zc = (cutoff[C - 1] * se[i] - loc[i]) * sd_inv;
              lp = pnorm5(zc, 0.0, 1.0, 1, 1);
            } else {
              const double z_hi = (cutoff[b - 1] * se[i] - loc[i]) * sd_inv;
              const double z_lo = (cutoff[b] * se[i] - loc[i]) * sd_inv;
              lp = log_phi_interval(z_lo, z_hi);
            }
            lt[b] = log_w[b] + lp;
            if (lt[b] > max_lt) max_lt = lt[b];
          }
          if (!std::isfinite(max_lt)) return -infinity;
          double s_exp = 0.0;
          for (int b = 0; b < B; ++b) {
            if (std::isfinite(lt[b])) s_exp += std::exp(lt[b] - max_lt);
          }
          log_Z = max_lt + std::log(s_exp);
        }
        ll += lwr - log_Z;
      }
      total += pw * ll;
    }
    return total + 0.5 * precisions.value() - normalizers.value();
  }
  void randomSample(double*, const Args&, const Index&, jags::RNG*) const override {
    throw std::logic_error("drmunisel requires observed outcomes");
  }
  void support(double* lo, double* hi, const Args&, const Index& len) const override {
    std::fill(lo, lo + len[0], -infinity);
    std::fill(hi, hi + len[0], infinity);
  }
};

// Exact rotated two-component multivariate normal distribution:
//   x ~ MVN(mean, V + a * I + b * 1 1^T)
// where V = Q diag(lam) Q^T (Q orthogonal; pass length-1 Q when V is diagonal)
// and u = Q^T 1. O(m) for diagonal V (length-1 Q); O(m^2) when rotating dense Q.
// Cancellation-free quadratic form works down to a = 0, b = 0.
class MvEig2 final: public jags::VectorDist {
public:
  MvEig2(): VectorDist("drmmv_eig2", 6) {}
  bool isSupportFixed(std::vector<bool> const&) const override { return true; }
  bool checkParameterLength(const Index& len) const override {
    if (len.size() != 6 || len[0] == 0) return false;
    const unsigned long m = len[0];
    return (len[1] == 1 || len[1] == m * m) && len[2] == m && len[3] == m &&
           len[4] == 1 && len[5] == 1;
  }
  bool checkParameterValue(const Args& p, const Index& len) const override {
    const unsigned long m = len[0];
    const double a = p[4][0], b = p[5][0];
    if (!std::isfinite(a) || a < 0.0 || !std::isfinite(b) || b < 0.0) return false;
    for (unsigned long i = 0; i < m; ++i) {
      if (!std::isfinite(p[0][i]) || !std::isfinite(p[2][i]) || !std::isfinite(p[3][i])) return false;
      if (!(p[2][i] + a > 0.0)) return false;
    }
    return true;
  }
  unsigned long length(const Index& len) const override { return len[0]; }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' The rotated Gaussian likelihood
  //'
  //' Scores blocks from `.eig2_graph()` and `.eig2_fixed_graph()` in the sampling eigenbasis.
  //'
  //' @section Model and estimand of the rotated Gaussian likelihood:
  //' For \eqn{m} observations with mean `mean` and covariance
  //' \eqn{M=V+aI+b\mathbf1\mathbf1^\top}, `drmmv_eig2` returns the joint log
  //' density conditional on the two variance components and the mean.
  //'
  //' @section Derivation:
  //' 1. Rotate the residual by \eqn{Q^\top} where \eqn{V=Q\operatorname{diag}(\lambda)Q^\top}.
  //'    This has absolute Jacobian one. With `z` the rotated residual,
  //'    \eqn{u=Q^\top\mathbf1} and \eqn{D=\operatorname{diag}(\lambda_i+a)},
  //'    its covariance is \eqn{D+buu^\top}. Diagonal `V` needs no rotation.
  //' 2. The determinant lemma gives `denom` \eqn{d=1+b u^\top D^{-1}u}
  //'    and `logdet` \eqn{=\sum_i\log D_{ii}+\log d}.
  //' 3. The inverse rank-one update gives the quadratic below. Expanding
  //'    the square proves equality for \eqn{c=u^\top D^{-1}z/d} when \eqn{b>0}.
  //' \deqn{z^\top D^{-1}z-b(u^\top D^{-1}z)^2/d=b c^2+\sum_i (z_i-bcu_i)^2/D_{ii}.}
  //' 4. Return \eqn{-(m\log(2\pi)+\mathrm{logdet}+\mathrm{quad})/2}.
  //'
  //' @section What must not change:
  //' At \eqn{b=0} the node sets \eqn{c=0} since only \eqn{bc} and \eqn{bc^2}
  //' matter. `.eig2_fixed_graph()` supplies zero `u` with \eqn{a=b=0}.
  //' Keep the positive diagonal requirement.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-mv-fastpaths.R`
  //' * `maths/checks/native-gaussian.wl`
  //' @noRd
  double logDensity(const double* x, jags::PDFType, const Args& p, const Index& len) const override {
    const int m = static_cast<int>(len[0]);
    const double* mean = p[0];
    const double* Q = p[1];
    const bool has_Q = (len[1] == static_cast<unsigned long>(m) * static_cast<unsigned long>(m));
    const double* lam = p[2];
    const double* u = p[3];
    const double a = p[4][0];
    const double b = p[5][0];

    double z_stack[64], r_stack[64];
    Vec z_heap, r_heap;
    double* z = (m <= 64) ? z_stack : (z_heap.resize(m), z_heap.data());
    if (!has_Q) {
      for (int i = 0; i < m; ++i) z[i] = x[i] - mean[i];
    } else {
      double* r = (m <= 64) ? r_stack : (r_heap.resize(m), r_heap.data());
      for (int i = 0; i < m; ++i) r[i] = x[i] - mean[i];
      for (int j = 0; j < m; ++j) {
        const double* col = Q + static_cast<std::size_t>(j) * static_cast<std::size_t>(m);
        double acc = 0.0;
        for (int i = 0; i < m; ++i) acc += col[i] * r[i];
        z[j] = acc;
      }
    }

    double logdet = 0.0, s_uu = 0.0, s_uz = 0.0;
    for (int i = 0; i < m; ++i) {
      const double di = lam[i] + a;
      if (!(di > 0.0)) return -infinity;
      const double inv_di = 1.0 / di;
      logdet += std::log(di);
      s_uu += u[i] * u[i] * inv_di;
      s_uz += u[i] * z[i] * inv_di;
    }
    const double denom = 1.0 + b * s_uu;
    if (!(denom > 0.0)) return -infinity;
    logdet += std::log(denom);
    const double c = (b > 0.0) ? (s_uz / denom) : 0.0;
    double quad = b * c * c;
    for (int i = 0; i < m; ++i) {
      const double diff = z[i] - b * c * u[i];
      quad += (diff * diff) / (lam[i] + a);
    }
    static const double log2pi = std::log(2.0 * pi);
    return -0.5 * (static_cast<double>(m) * log2pi + logdet + quad);
  }
  void randomSample(double*, const Args&, const Index&, jags::RNG*) const override {
    throw std::logic_error("drmmv_eig2 requires observed outcomes");
  }
  void support(double* lo, double* hi, const Args&, const Index& len) const override {
    std::fill(lo, lo + len[0], -infinity);
    std::fill(hi, hi + len[0], infinity);
  }
};

// Compact exact Schur-Woodbury multivariate normal distribution for crossed
// random effects with optional phylogenetic/known-R correlation:
//   x ~ MVN(mean, diag(v + w0) + w1 Z Z^T + S (w2 I_G + w3 R_G) S^T)
// where R_G = U_R diag(lam_R) U_R^T is pre-decomposed on the compact G x G
// species/group space (never passing observation-level m x m matrices to JAGS).
struct GroupedFactorCache {
  int m = 0, K = 0, G = 0;
  bool has_R = false, has_S = false, use_cinv = false, valid = false;
  bool struct_valid = false, p_valid = false, cinv_valid = false;
  double w0 = 0.0, w1 = 0.0, w2 = 0.0, w3 = 0.0;
  double p_w0 = -1.0, p_w1 = -1.0;
  double c_w2 = -1.0, c_w3 = -1.0;  // shares of w2 and w3
  std::uint64_t data_sig = 0;
  double logdet_A = 0.0, logdet_share = 0.0, logdet_total = 0.0;
  Vec v_data, z_raw, s_raw, U_raw, lam_data;
  std::vector<int> z_idx, s_idx;
  std::vector<int> st_off, st_rows;
  robma::tiled::Matrix U_tiles;  // G x G copy of U_R
  robma::tiled::Matrix P_mat;    // lower triangle of S^T A^-1 S (cached by w0, w1)
  robma::tiled::Matrix C_inv;    // lower triangle of (a I + b R)^-1 (cached by the shares a and b of w2 and w3)
  robma::tiled::Matrix scaled, L_B;
  Vec d_inv, sigma, s_eig;
  // Reused scratch buffers to avoid allocations across calls:
  Vec t_k, c_k, q_g, v_g, u_g, w_row;
};

inline std::uint64_t grouped_data_sig(int m, int G, bool has_R, const double* v,
                                      const double* z_id, const double* s_id,
                                      const double* U_R, const double* lam_R) {
  std::uint64_t h = 1469598103934665603ULL;
  auto mix = [&](std::uint64_t x) { h ^= x; h *= 1099511628211ULL; };
  mix(static_cast<std::uint64_t>(m));
  mix(static_cast<std::uint64_t>(G));
  mix(static_cast<std::uint64_t>(has_R ? 1 : 0));
  for (int i = 0; i < m; ++i) {
    mix(dbl_bits(v[i]));
    mix(dbl_bits(z_id[i]));
    mix(dbl_bits(s_id[i]));
  }
  if (has_R) {
    for (int g = 0; g < G; ++g) mix(dbl_bits(lam_R[g]));
    const std::size_t GG = static_cast<std::size_t>(G) * static_cast<std::size_t>(G);
    mix(dbl_bits(U_R[0]));
    mix(dbl_bits(U_R[GG / 2]));
    mix(dbl_bits(U_R[GG - 1]));
  }
  return h;
}

inline bool grouped_struct_eq(GroupedFactorCache& c, int m, int K, int G, bool has_R,
                              std::uint64_t sig, const double* v, const double* z_id,
                              const double* s_id, const double* U_R, const double* lam_R) {
  if (!c.struct_valid || c.m != m || c.K != K || c.G != G || c.has_R != has_R || c.data_sig != sig) {
    return false;
  }
  const std::size_t mb = static_cast<std::size_t>(m) * sizeof(double);
  if (std::memcmp(c.v_data.data(), v, mb) != 0) return false;
  if (std::memcmp(c.z_raw.data(), z_id, mb) != 0) return false;
  if (std::memcmp(c.s_raw.data(), s_id, mb) != 0) return false;
  if (has_R) {
    const std::size_t gb = static_cast<std::size_t>(G) * sizeof(double);
    if (std::memcmp(c.lam_data.data(), lam_R, gb) != 0) return false;
    if (std::memcmp(c.U_raw.data(), U_R, static_cast<std::size_t>(G) * gb) != 0) return false;
  }
  return true;
}

class MvGrouped final: public jags::VectorDist {
public:
  MvGrouped(): VectorDist("drmmv_grouped", 10) {}
  bool isSupportFixed(std::vector<bool> const&) const override { return true; }
  bool checkParameterLength(const Index& len) const override {
    if (len.size() != 10 || len[0] == 0) return false;
    const unsigned long m = len[0];
    if (len[1] != m || len[2] != m || len[3] != m) return false;
    if (len[6] != 1 || len[7] != 1 || len[8] != 1 || len[9] != 1) return false;
    if (len[4] == 1 && len[5] == 1) return true;
    return len[5] >= 1 && len[4] == len[5] * len[5];
  }
  bool checkParameterValue(const Args& p, const Index& len) const override {
    const unsigned long m = len[0];
    const double w0 = p[6][0], w1 = p[7][0], w2 = p[8][0], w3 = p[9][0];
    if (!std::isfinite(w0) || w0 < 0.0 || !std::isfinite(w1) || w1 < 0.0 ||
        !std::isfinite(w2) || w2 < 0.0 || !std::isfinite(w3) || w3 < 0.0) return false;
    for (unsigned long i = 0; i < m; ++i) {
      if (!std::isfinite(p[0][i]) || !std::isfinite(p[1][i]) || !(p[1][i] + w0 > 0.0)) return false;
    }
    return true;
  }
  unsigned long length(const Index& len) const override { return len[0]; }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' The crossed Gaussian likelihood
  //'
  //' Integrates study and group effects using matrices in group coordinates.
  //'
  //' @section Model and estimand of the crossed Gaussian likelihood:
  //' For the two membership matrices \eqn{Z,S} of `.grouped_graph()`, let
  //' \eqn{D=\operatorname{diag}(v_i+w_0)}, \eqn{A=D+w_1ZZ^\top} and
  //' \eqn{C=w_2 I+w_3 R}. Given the means and variance components,
  //' `drmmv_grouped` returns the log density of \eqn{x\sim N(\mu,A+SCS^\top)}.
  //'
  //' @section Derivation:
  //' 1. Since \eqn{Z^\top D^{-1}Z} is diagonal with entries `sigma`,
  //'    the determinant lemma and inverse update give
  //' \deqn{\log|A|=\sum_i\log D_{ii}+\sum_k\log(1+w_1\sigma_k),\qquad A^{-1}=D^{-1}-D^{-1}Z\operatorname{diag}(f_k)Z^\top D^{-1},\quad f_k=\frac{w_1}{1+w_1\sigma_k}.}
  //' 2. For \eqn{r=x-\mu} compute `t_k` from \eqn{Z^\top D^{-1}r} and
  //'    `c_k` as \eqn{f_k t_k}. Then \eqn{A^{-1}r=D^{-1}(r-Zc)}.
  //'    Expanding gives `quad_A` \eqn{=(r-Zc)^\top D^{-1}(r-Zc)+c^\top c/w_1},
  //'    omitting the penalty if \eqn{w_1=0}. Form `q_g` \eqn{=S^\top A^{-1}r}
  //'    and `P_mat` \eqn{=S^\top A^{-1}S} by group sums.
  //' 3. Factor \eqn{B=C^{-1}+P} only for supplied \eqn{R}, \eqn{w_3>0} and
  //'    \eqn{\lambda_{\min}(C)>10^{-12}\lambda_{\max}(C)}.
  //'    Write \eqn{C=tU\operatorname{diag}(a+b\lambda_g)U^\top} with
  //'    `total` \eqn{t=w_2+w_3} and shares \eqn{a=w_2/t,b=w_3/t}, using the supplied eigensystem
  //'    of \eqn{R}. Invert the eigenvalues
  //'    and add \eqn{G\log t} to `logdet_share`. Completing the square in
  //'    the group effects with exponent \eqn{-(u^\top Bu-2q^\top u)/2}
  //'    adds \eqn{\log|C|+\log|B|} to `logdet_A` and
  //'    subtracts \eqn{q^\top B^{-1}q} from `quad_A`.
  //' 4. Otherwise set \eqn{C=LL^\top} using square roots `s_eig`, taking
  //'    \eqn{L=\sqrt{w_2}I} for absent \eqn{R} or \eqn{w_3=0}. Integrating
  //'    standard normals gives \eqn{B=I+L^\top PL}. The determinant increment
  //'    is \eqn{\log|B|} and `u_g` is \eqn{L^\top q} in the same quadratic.
  //'    The Cholesky solve gives `quad_S` as a squared norm.
  //' 5. For zero `C` both increments vanish. Return
  //'    \eqn{-(m\log(2\pi)+\mathrm{logdet\_total}+\mathrm{quad})/2}.
  //'
  //' @section What must not change:
  //' Keep repeated memberships, the full group correlation and singular
  //' positive semidefinite group laws.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-mv-fastpaths.R`
  //' * `tests/testthat/test-phase-ab-regressions.R`
  //' * `maths/checks/native-gaussian.wl`
  //' @noRd
  double logDensity(const double* x, jags::PDFType, const Args& p, const Index& len) const override {
    const int m = static_cast<int>(len[0]);
    const double* mean = p[0];
    const double* v = p[1];
    const double* z_id = p[2];
    const double* s_id = p[3];
    const double* U_R = p[4];
    const double* lam_R = p[5];
    const bool has_R = (len[4] > 1 || (len[5] == 1 && len[4] == 1 && lam_R[0] >= 0.0 && U_R[0] != 0.0));
    const double w0 = p[6][0], w1 = p[7][0], w2 = p[8][0], w3 = p[9][0];

    int K = 0, G = 0;
    for (int i = 0; i < m; ++i) {
      const int zi = static_cast<int>(std::llround(z_id[i]));
      const int si = static_cast<int>(std::llround(s_id[i]));
      if (zi < 1 || si < 1) return -infinity;
      if (zi > K) K = zi;
      if (si > G) G = si;
    }
    if (has_R && static_cast<int>(len[5]) != G) return -infinity;

    const std::uint64_t sig = grouped_data_sig(m, G, has_R, v, z_id, s_id, U_R, lam_R);
    auto& slots = thread_cache<std::array<GroupedFactorCache, 8>>();
    GroupedFactorCache& c = slots[sig & 7u];
    const bool struct_hit = grouped_struct_eq(c, m, K, G, has_R, sig, v, z_id, s_id, U_R, lam_R);
    const bool hit = struct_hit && c.valid &&
                     c.w0 == w0 && c.w1 == w1 && c.w2 == w2 && c.w3 == w3;
    if (!hit) {
      c.valid = false;
      if (!struct_hit) {
        c.struct_valid = false;
        c.p_valid = false;
        c.cinv_valid = false;
        c.v_data.assign(v, v + m);
        c.z_raw.assign(z_id, z_id + m);
        c.s_raw.assign(s_id, s_id + m);
        c.z_idx.resize(m);
        c.s_idx.resize(m);
        std::vector<int> counts(K, 0);
        for (int i = 0; i < m; ++i) {
          c.z_idx[i] = static_cast<int>(std::llround(z_id[i])) - 1;
          c.s_idx[i] = static_cast<int>(std::llround(s_id[i])) - 1;
          ++counts[c.z_idx[i]];
        }
        c.st_off.assign(K + 1, 0);
        for (int k = 0; k < K; ++k) c.st_off[k + 1] = c.st_off[k] + counts[k];
        c.st_rows.resize(m);
        std::vector<int> pos = c.st_off;
        for (int i = 0; i < m; ++i) c.st_rows[pos[c.z_idx[i]]++] = i;
        if (has_R) {
          const std::size_t GG = static_cast<std::size_t>(G) * static_cast<std::size_t>(G);
          c.lam_data.assign(lam_R, lam_R + G);
          c.U_raw.assign(U_R, U_R + GG);
          c.U_tiles.reset(G);
          for (int col = 0; col < G; ++col) {
            const double* ucol = U_R + static_cast<std::size_t>(col) * static_cast<std::size_t>(G);
            for (int row = 0; row < G; ++row) c.U_tiles.at(row, col) = ucol[row];
          }
        } else {
          c.lam_data.clear();
          c.U_raw.clear();
        }
        c.m = m; c.K = K; c.G = G; c.has_R = has_R;
        c.data_sig = sig;
        c.struct_valid = true;
      }
      c.w0 = w0; c.w1 = w1; c.w2 = w2; c.w3 = w3;
      c.has_S = (w2 > 0.0) || (has_R && w3 > 0.0);

      // Step 1: recompute A^-1 and P = S^T A^-1 S ONLY when (w0, w1) change.
      if (!c.p_valid || c.p_w0 != w0 || c.p_w1 != w1) {
        c.p_valid = false;
        c.d_inv.resize(m);
        c.sigma.assign(K, 0.0);
        double logdet_A = 0.0;
        for (int i = 0; i < m; ++i) {
          const double di = v[i] + w0;
          if (!(di > 0.0)) return -infinity;
          c.d_inv[i] = 1.0 / di;
          logdet_A += std::log(di);
          c.sigma[c.z_idx[i]] += c.d_inv[i];
        }
        if (w1 > 0.0) {
          for (int k = 0; k < K; ++k) logdet_A += std::log(1.0 + w1 * c.sigma[k]);
        }
        c.logdet_A = logdet_A;
        c.P_mat.reset(G);
        for (int i = 0; i < m; ++i) c.P_mat.at(c.s_idx[i], c.s_idx[i]) += c.d_inv[i];
        if (w1 > 0.0) {
          Vec sp_w(G, 0.0);
          std::vector<int> touched;
          touched.reserve(16);
          for (int k = 0; k < K; ++k) {
            touched.clear();
            for (int ptr = c.st_off[k]; ptr < c.st_off[k + 1]; ++ptr) {
              const int i = c.st_rows[ptr];
              const int s = c.s_idx[i];
              if (sp_w[s] == 0.0) touched.push_back(s);
              sp_w[s] += c.d_inv[i];
            }
            const double sc = w1 / (1.0 + w1 * c.sigma[k]);
            for (std::size_t a = 0; a < touched.size(); ++a) {
              const int sa = touched[a];
              const double wa = sc * sp_w[sa];
              for (std::size_t b = 0; b <= a; ++b) {
                const int sb = touched[b];
                const double delta = wa * sp_w[sb];
                c.P_mat.at(std::max(sa, sb), std::min(sa, sb)) -= delta;
              }
            }
            for (int s : touched) sp_w[s] = 0.0;
          }
        }
        c.p_w0 = w0; c.p_w1 = w1; c.p_valid = true;
      }

      if (!c.has_S) {
        c.use_cinv = false;
        c.logdet_total = c.logdet_A;
      } else {
        c.s_eig.resize(G);
        c.L_B.reset(G);
        const std::size_t tiles = c.L_B.x.size();
        double logdet_C = 0.0;
        // Check if C = w2 I + w3 R is well-conditioned strictly PD -> fast C^-1 + P path!
        bool pd_C = false;
        if (has_R && w3 > 0.0) {
          double mn = infinity, mx = 0.0;
          for (int g = 0; g < G; ++g) {
            const double ev = w2 + w3 * lam_R[g];
            if (ev < mn) mn = ev;
            if (ev > mx) mx = ev;
          }
          pd_C = (mn > 0.0 && mn > 1e-12 * mx);
        }
        if (pd_C) {
          c.use_cinv = true;
          // The inverse follows the shares of w2 and w3; a change of the total only scales it.
          const double total = w2 + w3, a = w2 / total, b = w3 / total;
          if (!c.cinv_valid || !(std::abs(a - c.c_w2) <= 1e-15 * a) || !(std::abs(b - c.c_w3) <= 1e-15 * b)) {
            c.cinv_valid = false;
            c.logdet_share = 0.0;
            c.w_row.resize(G);
            for (int g = 0; g < G; ++g) {
              const double ev = a + b * lam_R[g];
              c.logdet_share += std::log(ev);
              c.w_row[g] = 1.0 / ev;
            }
            c.scaled = c.U_tiles;
            c.C_inv.reset(G);
            for (std::size_t j = 0; j < c.C_inv.panels; ++j) {
              double* right = c.scaled.panel(j);
              for (int k = 0; k < G; ++k) for (int r = 0; r < 4; ++r) right[4 * k + r] *= c.w_row[k];
              for (std::size_t i = j; i < c.C_inv.panels; ++i) {
                robma::tiled::product(G, c.U_tiles.panel(i), right, c.C_inv.panel(i) + 16 * j);
              }
            }
            c.c_w2 = a;
            c.c_w3 = b;
            c.cinv_valid = true;
          }
          logdet_C = c.logdet_share + G * std::log(total);
          for (std::size_t k = 0; k < tiles; ++k) c.L_B.x[k] = c.C_inv.x[k] / total + c.P_mat.x[k];
        } else if (!has_R || w3 == 0.0) {
          c.use_cinv = false;
          const double sw2 = std::sqrt(w2);
          std::fill(c.s_eig.begin(), c.s_eig.end(), sw2);
          for (std::size_t k = 0; k < tiles; ++k) c.L_B.x[k] = w2 * c.P_mat.x[k];
          for (int g = 0; g < G; ++g) c.L_B.at(g, g) += 1.0;
        } else {
          // Exact boundary fallback (w2 == 0 with singular R): B = I + L_C^T P L_C >= I.
          c.use_cinv = false;
          for (int g = 0; g < G; ++g) c.s_eig[g] = std::sqrt(std::max(0.0, w2 + w3 * lam_R[g]));
          Vec T(static_cast<std::size_t>(G) * static_cast<std::size_t>(G), 0.0);
          for (int col = 0; col < G; ++col) {
            const double* ucol = U_R + static_cast<std::size_t>(col) * static_cast<std::size_t>(G);
            double* tcol = T.data() + static_cast<std::size_t>(col) * static_cast<std::size_t>(G);
            for (int k = 0; k < G; ++k) {
              const double uk = ucol[k];
              if (uk == 0.0) continue;
              for (int i = 0; i < G; ++i) tcol[i] += c.P_mat.at(std::max(i, k), std::min(i, k)) * uk;
            }
          }
          for (int j = 0; j < G; ++j) {
            const double sj = c.s_eig[j];
            const double* tcol = T.data() + static_cast<std::size_t>(j) * static_cast<std::size_t>(G);
            for (int i = j; i < G; ++i) {
              const double si = c.s_eig[i];
              double val = 0.0;
              if (si > 0.0 && sj > 0.0) {
                const double* ucol = U_R + static_cast<std::size_t>(i) * static_cast<std::size_t>(G);
                double dot = 0.0;
                for (int k = 0; k < G; ++k) dot += ucol[k] * tcol[k];
                val = si * sj * dot;
              }
              c.L_B.at(i, j) = (i == j ? 1.0 : 0.0) + val;
            }
          }
        }
        double logdet_B = 0.0;
        if (!robma::tiled::cholesky(c.L_B, logdet_B)) return -infinity;
        c.logdet_total = c.logdet_A + logdet_C + logdet_B;
      }
      c.valid = true;
    }

    // Fast O(m + G^2) quadratic form evaluation (hits cache on all location moves!).
    c.t_k.assign(K, 0.0);
    c.c_k.assign(K, 0.0);
    for (int i = 0; i < m; ++i) {
      c.t_k[c.z_idx[i]] += (x[i] - mean[i]) * c.d_inv[i];
    }
    double quad_A = 0.0;
    if (w1 > 0.0) {
      for (int k = 0; k < K; ++k) {
        const double ck = (w1 * c.t_k[k]) / (1.0 + w1 * c.sigma[k]);
        c.c_k[k] = ck;
        quad_A += (ck * ck) / w1;
      }
    }
    if (c.has_S) c.q_g.assign(G, 0.0);
    for (int i = 0; i < m; ++i) {
      const double diff = (x[i] - mean[i]) - c.c_k[c.z_idx[i]];
      const double wdiff = diff * c.d_inv[i];
      quad_A += diff * wdiff;
      if (c.has_S) c.q_g[c.s_idx[i]] += wdiff;
    }
    double quad = quad_A;
    if (c.has_S) {
      if (c.use_cinv) {
        // Solve L_H u = q directly (ZERO U_R^T q matvec!).
        c.u_g = c.q_g;
      } else {
        c.v_g.resize(G);
        if (!has_R || w3 == 0.0) {
          const double sw2 = c.s_eig[0];
          for (int g = 0; g < G; ++g) c.v_g[g] = sw2 * c.q_g[g];
        } else {
          for (int g = 0; g < G; ++g) {
            const double sg = c.s_eig[g];
            if (sg == 0.0) { c.v_g[g] = 0.0; continue; }
            const double* ucol = U_R + static_cast<std::size_t>(g) * static_cast<std::size_t>(G);
            double dot = 0.0;
            for (int k = 0; k < G; ++k) dot += ucol[k] * c.q_g[k];
            c.v_g[g] = sg * dot;
          }
        }
        c.u_g = c.v_g;
      }
      const double quad_S = robma::tiled::solve(c.L_B, c.u_g.data());
      quad = std::max(0.0, quad_A - quad_S);
    }
    static const double log2pi = std::log(2.0 * pi);
    return -0.5 * (static_cast<double>(m) * log2pi + c.logdet_total + quad);
  }
  void randomSample(double*, const Args&, const Index&, jags::RNG*) const override {
    throw std::logic_error("drmmv_grouped requires observed outcomes");
  }
  void support(double* lo, double* hi, const Args&, const Index& len) const override {
    std::fill(lo, lo + len[0], -infinity);
    std::fill(hi, hi + len[0], infinity);
  }
};

// Sparse symmetric matrix D + E of a fixed pattern, factored as L diag(d) L^T
// after a minimum-degree ordering. Column v stores its later-eliminated rows.
struct SparseLDL {
  int n = 0;
  std::vector<int> order, start, row, target;
  Vec diag, x;
  double work = 0.0;

  // work counts the element updates of one factorization. Return false before
  // storing anything when it exceeds the limit.
  bool analyze(int size, const std::vector<std::pair<int, int>>& edges, double limit = infinity,
               bool store = true) {
    n = size;
    work = 0.0;
    std::vector<std::vector<int>> next(n);
    auto connect = [&](int a, int b) {
      auto at = std::lower_bound(next[a].begin(), next[a].end(), b);
      if (at == next[a].end() || *at != b) next[a].insert(at, b);
    };
    for (const auto& e : edges) { connect(e.first, e.second); connect(e.second, e.first); }
    std::vector<int> position(n, -1);
    order.clear();
    for (int step = 0; step < n; ++step) {
      int v = -1;
      for (int i = 0; i < n; ++i) {
        if (position[i] < 0 && (v < 0 || next[i].size() < next[v].size())) v = i;
      }
      position[v] = step;
      order.push_back(v);
      work += 0.5 * next[v].size() * (next[v].size() - 1.0);
      if (work > limit) return false;
      for (int a : next[v]) {
        next[a].erase(std::lower_bound(next[a].begin(), next[a].end(), v));
        for (int b : next[v]) if (b != a) connect(a, b);
      }
    }
    if (!store) return true;
    start.assign(n + 1, 0);
    row.clear();
    for (int v = 0; v < n; ++v) {
      std::sort(next[v].begin(), next[v].end(), [&](int a, int b) { return position[a] < position[b]; });
      start[v] = static_cast<int>(row.size());
      row.insert(row.end(), next[v].begin(), next[v].end());
    }
    start[n] = static_cast<int>(row.size());
    // Where the product of two rows of a column goes, in the order factor() needs them.
    this->position = position;
    target.clear();
    target.reserve(static_cast<std::size_t>(work));
    for (int v : order) {
      for (int a = start[v]; a < start[v + 1]; ++a) {
        for (int b = a + 1; b < start[v + 1]; ++b) target.push_back(entry(row[a], row[b]));
      }
    }
    diag.assign(n, 0.0);
    x.assign(row.size(), 0.0);
    return true;
  }
  // Place of the off-diagonal element (a, b) in the pattern.
  int entry(int a, int b) const {
    if (position[a] > position[b]) std::swap(a, b);
    const auto first = row.begin() + start[a], last = row.begin() + start[a + 1];
    return static_cast<int>(std::lower_bound(first, last, b, [&](int i, int j) {
      return position[i] < position[j];
    }) - row.begin());
  }
  // See `MvTree::logDensity()` for the model and derivation.
  bool factor(double& logdet) {
    std::size_t t = 0;
    logdet = 0.0;
    for (int v : order) {
      const double pivot = diag[v];
      if (!(pivot > 0.0) || !std::isfinite(pivot)) return false;
      logdet += std::log(pivot);
      for (int a = start[v]; a < start[v + 1]; ++a) {
        const double value = x[a], l = value / pivot;
        diag[row[a]] -= l * value;
        for (int b = a + 1; b < start[v + 1]; ++b) x[target[t++]] -= l * x[b];
        x[a] = l;
      }
    }
    return true;
  }
  // rhs^T (matrix)^-1 rhs; overwrites rhs.
  // See `MvTree::logDensity()` for the model and derivation.
  double quadratic(double* rhs) const {
    double out = 0.0;
    for (int v : order) {
      const double value = rhs[v];
      if (value == 0.0) continue;
      out += value * value / diag[v];
      for (int a = start[v]; a < start[v + 1]; ++a) rhs[row[a]] -= x[a] * value;
    }
    return out;
  }
private:
  std::vector<int> position;
};

// Normal outcomes with the covariance of drmmv_grouped when R is the covariance
// of a tree: R[i, j] is the length shared by the paths from the root to i and j.
// The study effects and the values at all nodes of the tree are latent normal
// variables, whose joint precision has one element per branch and per observed
// pair of study and group. parent 0 is the root, study 0 is no study effect.
class MvTree final: public jags::VectorDist {
  struct Cache {
    bool ready = false, valid = false;
    int m = 0, nodes = 0, studies = 0;
    Vec data, d_inv, rhs;
    double w[4] = {}, logdet = 0.0;
    std::vector<int> study, tip, parent, branch, cell;
    std::vector<char> is_tip;
    SparseLDL matrix;
  };
public:
  static std::vector<std::pair<int, int>> pattern(const std::vector<int>& study, const std::vector<int>& tip,
                                                  const std::vector<int>& parent) {
    const int nodes = static_cast<int>(parent.size());
    std::vector<std::pair<int, int>> edges;
    for (int i = 0; i < nodes; ++i) if (parent[i] >= 0) edges.emplace_back(i, parent[i]);
    for (std::size_t i = 0; i < tip.size(); ++i) if (study[i] >= 0) edges.emplace_back(tip[i], nodes + study[i]);
    return edges;
  }
private:
  static void build(Cache& c, const Args& p, int m, int nodes) {
    c.ready = c.valid = false;
    c.m = m;
    c.nodes = nodes;
    c.study.resize(m);
    c.tip.resize(m);
    c.studies = 0;
    for (int i = 0; i < m; ++i) {
      c.study[i] = static_cast<int>(p[2][i]) - 1;
      c.tip[i] = static_cast<int>(p[3][i]) - 1;
      c.studies = std::max(c.studies, c.study[i] + 1);
    }
    c.parent.resize(nodes);
    for (int i = 0; i < nodes; ++i) c.parent[i] = static_cast<int>(p[4][i]) - 1;
    c.matrix.analyze(nodes + c.studies, pattern(c.study, c.tip, c.parent));
    c.is_tip.assign(nodes, 1);
    c.branch.assign(nodes, -1);
    for (int i = 0; i < nodes; ++i) {
      if (c.parent[i] < 0) continue;
      c.is_tip[c.parent[i]] = 0;
      c.branch[i] = c.matrix.entry(i, c.parent[i]);
    }
    c.cell.assign(m, -1);
    for (int i = 0; i < m; ++i) if (c.study[i] >= 0) c.cell[i] = c.matrix.entry(c.tip[i], nodes + c.study[i]);
    c.d_inv.resize(m);
    c.data.resize(static_cast<std::size_t>(3) * m + 2 * nodes);
    double* at = c.data.data();
    for (int j = 1; j < 6; ++j) at = std::copy_n(p[j], j < 4 ? m : nodes, at);
    c.ready = true;
  }
  static bool same(const Cache& c, const Args& p, int m, int nodes) {
    if (!c.ready || c.m != m || c.nodes != nodes) return false;
    const double* at = c.data.data();
    for (int j = 1; j < 6; ++j) {
      const int size = j < 4 ? m : nodes;
      if (!std::equal(at, at + size, p[j])) return false;
      at += size;
    }
    return true;
  }
  // The blocks seen by one thread, found by a hash of their fixed arguments.
  // size is in units of 4 bytes. Its limit exceeds what .grouped_graph() admits
  // for one model, so only blocks of earlier models are dropped.
  struct Blocks {
    std::unordered_map<std::uint64_t, Cache> entries;
    double size = 0.0;
  };
  static Cache& find(const Args& p, int m, int nodes) {
    std::uint64_t key = static_cast<std::uint64_t>(m);
    for (int j = 1; j < 6; ++j) {
      const int size = j < 4 ? m : nodes;
      for (int i = 0; i < size; ++i) {
        key = (key ^ dbl_bits(p[j][i])) * 0x9e3779b97f4a7c15ULL;
        key ^= key >> 32;
      }
    }
    Blocks& blocks = thread_cache<Blocks>();
    if (blocks.size > 2e7 && !blocks.entries.count(key)) blocks = Blocks();
    Cache& c = blocks.entries[key];
    if (!same(c, p, m, nodes)) {
      build(c, p, m, nodes);
      blocks.size += c.matrix.work + 40.0 * (m + nodes);
    }
    return c;
  }
  // See `MvTree::logDensity()` for the model and derivation.
  static bool factor(Cache& c, const Args& p) {
    const double w0 = c.w[0], w1 = c.w[1], w2 = c.w[2], w3 = c.w[3];
    const double* length = p[5];
    SparseLDL& a = c.matrix;
    std::fill(a.diag.begin(), a.diag.end(), 0.0);
    std::fill(a.x.begin(), a.x.end(), 0.0);
    double logdet = 0.0;
    // Branches are independent normal steps. Without any tree variance the tips
    // carry no effect, and without w3 they are independent of the inner nodes.
    const bool effects = w2 > 0.0 || w3 > 0.0;
    for (int i = 0; i < c.nodes; ++i) {
      const double step = w3 * length[i] + (c.is_tip[i] ? w2 : 0.0);
      if (!(step > 0.0)) {
        if (c.is_tip[i] && effects) return false;
        a.diag[i] += 1.0;
        continue;
      }
      a.diag[i] += 1.0 / step;
      logdet += std::log(step);
      if (w3 > 0.0 && c.parent[i] >= 0) {
        a.diag[c.parent[i]] += 1.0 / step;
        a.x[c.branch[i]] -= 1.0 / step;
      }
    }
    // Study effects are scaled to unit variance.
    const double root = std::sqrt(w1);
    for (int k = 0; k < c.studies; ++k) a.diag[c.nodes + k] = 1.0;
    for (int i = 0; i < c.m; ++i) {
      const double d = p[1][i] + w0;
      c.d_inv[i] = 1.0 / d;
      logdet += std::log(d);
      if (effects) a.diag[c.tip[i]] += c.d_inv[i];
      if (c.study[i] < 0) continue;
      a.diag[c.nodes + c.study[i]] += w1 * c.d_inv[i];
      if (effects) a.x[c.cell[i]] += root * c.d_inv[i];
    }
    double inner = 0.0;
    if (!a.factor(inner)) return false;
    c.logdet = logdet + inner;
    return true;
  }
public:
  MvTree(): VectorDist("drmmv_tree", 10) {}
  bool isSupportFixed(std::vector<bool> const&) const override { return true; }
  bool checkParameterLength(const Index& len) const override {
    return len.size() == 10 && len[0] > 0 && len[1] == len[0] && len[2] == len[0] && len[3] == len[0] &&
      len[4] > 0 && len[5] == len[4] && len[6] == 1 && len[7] == 1 && len[8] == 1 && len[9] == 1;
  }
  bool checkParameterValue(const Args& p, const Index& len) const override {
    for (int j = 6; j < 10; ++j) if (!std::isfinite(p[j][0]) || p[j][0] < 0.0) return false;
    for (unsigned long i = 0; i < len[0]; ++i) {
      if (!std::isfinite(p[0][i]) || !std::isfinite(p[1][i]) || !(p[1][i] + p[6][0] > 0.0)) return false;
      if (!(p[2][i] >= 0.0) || p[2][i] > len[0] || !(p[3][i] >= 1.0) || p[3][i] > len[4]) return false;
    }
    // Children come before their parents, so the branches cannot form a cycle.
    for (unsigned long i = 0; i < len[4]; ++i) {
      if (!std::isfinite(p[5][i]) || !(p[5][i] > 0.0)) return false;
      if (p[4][i] != 0.0 && (!(p[4][i] > i + 1.0) || p[4][i] > len[4])) return false;
    }
    return true;
  }
  unsigned long length(const Index& len) const override { return len[0]; }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' The tree Gaussian likelihood
  //'
  //' Integrates the branch increments and study effects of `.grouped_graph()`.
  //'
  //' @section Model and estimand of the tree Gaussian likelihood:
  //' `drmmv_tree` returns the joint log density for `MvGrouped::logDensity()`
  //' when \eqn{R_{ij}} is shared path length. Given the variance components,
  //' independent Gaussian increments have variance \eqn{w_3 l_j} on branch
  //' \eqn{j}, plus \eqn{w_2} at tips. A study contributes one shared standard
  //' normal times \eqn{\sqrt{w_1}}. Row noise has variance \eqn{D_{ii}=v_i+w_0}.
  //'
  //' @section Derivation:
  //' 1. Write \eqn{r=x-\mu=Fu+\epsilon}, with `u` here denoting node values
  //'    and standard study effects. Each row of \eqn{F} reads its tip and
  //'    scaled study, omitting absent effects. Shared increments give precisely
  //'    the covariance \eqn{w_3 R} between tips.
  //' 2. `MvTree::factor()` builds precision \eqn{P} from unit study diagonals
  //'    and \eqn{(u_j-u_{\rm parent})^2/\mathrm{step}_j} for active increments.
  //'    An absent parent has value zero. A retained root includes its
  //'    stem variance \eqn{w_3 l_j}. The triangular map to increments has
  //'    unit determinant, so \eqn{-\log|P|=\sum_{j:\mathrm{step}_j>0}\log\mathrm{step}_j}.
  //'    Unused unit precisions cancel. At \eqn{w_3=0} active tips stand alone.
  //' 3. Complete the square with \eqn{B=P+F^\top D^{-1}F} and `rhs`
  //'    \eqn{h=F^\top D^{-1}r}. Integration cancels the latent normal constants.
  //' \deqn{\ell=-\tfrac12[m\log(2\pi)+\log|D|-\log|P|+\log|B|+r^\top D^{-1}r-h^\top B^{-1}h].}
  //' 4. `SparseLDL::factor()` eliminates each pivot \eqn{d} with column
  //'    below it \eqn{a}, subtracting \eqn{aa^\top/d} from the remaining
  //'    matrix. The sum of log pivots is `inner`. In the same order
  //'    `SparseLDL::quadratic()` accumulates squared forward solutions divided
  //'    by pivots, giving the last term to subtract from `quad`.
  //'
  //' @section What must not change:
  //' A study shared across tips couples their precision equations. Preserve
  //' the determinant contribution of every active branch.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-mv-fastpaths.R`
  //' * `maths/checks/native-gaussian.wl`
  //' @noRd
  double logDensity(const double* x, jags::PDFType, const Args& p, const Index& len) const override {
    const int m = static_cast<int>(len[0]), nodes = static_cast<int>(len[4]);
    Cache& c = find(p, m, nodes);
    if (!c.valid || c.w[0] != p[6][0] || c.w[1] != p[7][0] || c.w[2] != p[8][0] || c.w[3] != p[9][0]) {
      for (int j = 0; j < 4; ++j) c.w[j] = p[6 + j][0];
      c.valid = factor(c, p);
      if (!c.valid) return -infinity;
    }
    const bool effects = c.w[2] > 0.0 || c.w[3] > 0.0;
    const double root = std::sqrt(c.w[1]);
    c.rhs.assign(nodes + c.studies, 0.0);
    double quad = 0.0;
    for (int i = 0; i < m; ++i) {
      const double r = x[i] - p[0][i], weighted = r * c.d_inv[i];
      quad += r * weighted;
      if (effects) c.rhs[c.tip[i]] += weighted;
      if (c.study[i] >= 0) c.rhs[nodes + c.study[i]] += root * weighted;
    }
    quad = std::max(0.0, quad - c.matrix.quadratic(c.rhs.data()));
    static const double log2pi = std::log(2.0 * pi);
    return -0.5 * (m * log2pi + c.logdet + quad);
  }
  void randomSample(double*, const Args&, const Index&, jags::RNG*) const override {
    throw std::logic_error("drmmv_tree requires observed outcomes");
  }
  void support(double* lo, double* hi, const Args&, const Index& len) const override {
    std::fill(lo, lo + len[0], -infinity);
    std::fill(hi, hi + len[0], infinity);
  }
};

// Deterministic packed lower-triangular Cholesky of a general MV covariance block:
//   M[i, j] = known[i, j] + sum_q w[q] * s_{q, i} * s_{q, j} * K_q[i, j]
// JAGS caches this deterministic node automatically across all location moves,
// eliminating dense total[i,j] nodes, inverse(), and LAPACK dsyev inside dmnorm.
class BlockCovChol final: public jags::VectorFunction {
  static unsigned long dim_of(const Index& len) {
    if (len.size() != 4 || len[0] == 0 || len[1] == 0 || len[2] != len[0] * len[1]) return 0;
    const unsigned long m = static_cast<unsigned long>(std::llround(std::sqrt(static_cast<double>(len[0]))));
    if (m == 0 || m * m != len[0]) return 0;
    if (len[3] != m && len[3] != m * len[1]) return 0;
    return m;
  }
public:
  BlockCovChol(): VectorFunction("rmblockchol", 4) {}
  bool checkParameterLength(const Index& len) const override { return dim_of(len) > 0; }
  unsigned long length(const Index& len, const Args&) const override {
    const unsigned long m = dim_of(len);
    return m * (m + 1) / 2;
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' The total covariance factor
  //'
  //' Prepares a dense observation block for `MvChol::logDensity()` in `.covariance_graph()`.
  //'
  //' @section Model and estimand of the total covariance factor:
  //' For a Gaussian block with known sampling covariance `known` and independent
  //' random sources, `rmblockchol` returns packed \eqn{L} with
  //' \eqn{LL^\top=M=V+\sum_q w_qD_qK_qD_q}, where \eqn{D_q} contains row SDs.
  //'
  //' @section Derivation:
  //' 1. Add `wsi` times `sq[j]` times the kernel entry to each lower entry of
  //'    `known`. A shared `sd` vector supplies every \eqn{D_q} when applicable.
  //' 2. With \eqn{z=M_{ij}-\sum_{k<j}L_{ik}L_{jk}} the diagonal is
  //'    \eqn{\sqrt z} and a lower off-diagonal is \eqn{z/L_{jj}}. Store rows
  //'    consecutively for `MvChol::logDensity()`.
  //'
  //' @section What must not change:
  //' The observation covariance must be positive definite. A failed pivot
  //' invalidates the factor.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-mv-fastpaths.R`
  //' @noRd
  void evaluate(double* value, const Args& arg, const Index& len) const override {
    const int m = static_cast<int>(dim_of(len));
    const int M = static_cast<int>(len[1]);
    const std::size_t mm = static_cast<std::size_t>(m) * static_cast<std::size_t>(m);
    const double* known = arg[0];
    const double* w = arg[1];
    const double* K = arg[2];
    const double* sd = arg[3];
    const bool per_kernel = (len[3] == static_cast<unsigned long>(m) * static_cast<unsigned long>(M));
    const int packed = m * (m + 1) / 2;

    for (int i = 0; i < m; ++i) {
      double* row = value + (i * (i + 1)) / 2;
      for (int j = 0; j <= i; ++j) row[j] = known[i + m * j];
    }
    for (int q = 0; q < M; ++q) {
      const double wq = w[q];
      if (wq == 0.0) continue;
      const double* Kq = K + static_cast<std::size_t>(q) * mm;
      const double* sq = per_kernel ? (sd + static_cast<std::size_t>(q) * static_cast<std::size_t>(m)) : sd;
      for (int i = 0; i < m; ++i) {
        const double wsi = wq * sq[i];
        if (wsi == 0.0) continue;
        double* row = value + (i * (i + 1)) / 2;
        for (int j = 0; j <= i; ++j) {
          row[j] += wsi * sq[j] * Kq[i + m * j];
        }
      }
    }
    for (int i = 0; i < m; ++i) {
      double* row_i = value + (i * (i + 1)) / 2;
      for (int j = 0; j <= i; ++j) {
        const double* row_j = value + (j * (j + 1)) / 2;
        double z = row_i[j];
        for (int k = 0; k < j; ++k) z -= row_i[k] * row_j[k];
        if (j == i) {
          if (!(z > 0.0) || !std::isfinite(z)) {
            std::fill(value, value + packed, std::numeric_limits<double>::quiet_NaN());
            return;
          }
          row_i[i] = std::sqrt(z);
        } else {
          row_i[j] = z / row_j[j];
        }
      }
    }
  }
};

class MvChol final: public jags::VectorDist {
public:
  MvChol(): VectorDist("drmmvchol", 2) {}
  bool isSupportFixed(std::vector<bool> const&) const override { return true; }
  bool checkParameterLength(const Index& len) const override {
    return len.size() == 2 && len[0] > 0 && len[1] == len[0] * (len[0] + 1) / 2;
  }
  bool checkParameterValue(const Args& p, const Index& len) const override {
    const unsigned long m = len[0];
    const unsigned long packed = len[1];
    for (unsigned long i = 0; i < m; ++i) {
      if (!std::isfinite(p[0][i])) return false;
    }
    for (unsigned long k = 0; k < packed; ++k) {
      if (!std::isfinite(p[1][k])) return false;
    }
    for (unsigned long i = 0; i < m; ++i) {
      if (!(p[1][(i * (i + 1)) / 2 + i] > 0.0)) return false;
    }
    return true;
  }
  unsigned long length(const Index& len) const override { return len[0]; }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' The factored JAGS likelihood
  //'
  //' Scores one observation vector given the factor from `BlockCovChol::evaluate()`.
  //'
  //' @section Model and estimand of the factored JAGS likelihood:
  //' `drmmvchol` returns the joint log density of \eqn{x\sim N(\mu,LL^\top)}
  //' at fixed `mean` and packed lower factor `L`.
  //'
  //' @section Derivation:
  //' 1. Solve \eqn{Lu=x-\mu} by subtracting previous products from `v`
  //'    then dividing by `lii`. This gives independent standard normals.
  //' 2. The absolute Jacobian is \eqn{\prod_i L_{ii}^{-1}}. Thus `logdet`
  //'    and `quad` give
  //' \deqn{\ell=-\tfrac12[m\log(2\pi)+2\sum_i\log L_{ii}+\sum_i u_i^2].}
  //'
  //' @section What must not change:
  //' `L` factors the covariance. Keep the log determinant even on a location update.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-mv-fastpaths.R`
  //' @noRd
  double logDensity(const double* x, jags::PDFType, const Args& p, const Index& len) const override {
    const int m = static_cast<int>(len[0]);
    const double* mean = p[0];
    const double* L = p[1];
    double u_stack[64];
    Vec u_heap;
    double* u = (m <= 64) ? u_stack : (u_heap.resize(m), u_heap.data());
    double logdet = 0.0, quad = 0.0;
    for (int i = 0; i < m; ++i) {
      const double* row = L + (i * (i + 1)) / 2;
      double v = x[i] - mean[i];
      for (int j = 0; j < i; ++j) v -= row[j] * u[j];
      const double lii = row[i];
      const double ui = v / lii;
      u[i] = ui;
      logdet += 2.0 * std::log(lii);
      quad += ui * ui;
    }
    static const double log2pi = std::log(2.0 * pi);
    return -0.5 * (static_cast<double>(m) * log2pi + logdet + quad);
  }
  void randomSample(double*, const Args&, const Index&, jags::RNG*) const override {
    throw std::logic_error("drmmvchol requires observed outcomes");
  }
  void support(double* lo, double* hi, const Args&, const Index& len) const override {
    std::fill(lo, lo + len[0], -infinity);
    std::fill(hi, hi + len[0], infinity);
  }
};

// Deterministic dense MV covariance block assembler:
//   M[i, j] = known[i, j] + sum_q w[q] * s_{q, i} * s_{q, j} * K_q[i, j]
// Eliminates O(m^2) JAGS scalar inner/M deterministic nodes in selection blocks.
class BlockCov final: public jags::VectorFunction {
  static unsigned long dim_of(const Index& len) {
    if (len.size() != 4 || len[0] == 0 || len[1] == 0 || len[2] != len[0] * len[1]) return 0;
    const unsigned long m = static_cast<unsigned long>(std::llround(std::sqrt(static_cast<double>(len[0]))));
    if (m == 0 || m * m != len[0]) return 0;
    if (len[3] != 1 && len[3] != m && len[3] != m * len[1]) return 0;
    return m;
  }
public:
  BlockCov(): VectorFunction("rmblockcov", 4) {}
  bool checkParameterLength(const Index& len) const override { return dim_of(len) > 0; }
  bool checkParameterValue(const Args& arg, const Index& len) const override {
    for (int k = 0; k < 4; ++k) {
      for (unsigned long i = 0; i < len[k]; ++i) {
        if (!std::isfinite(arg[k][i])) return false;
      }
    }
    for (unsigned long i = 0; i < len[3]; ++i) {
      if (!(arg[3][i] >= 0.0)) return false;
    }
    return true;
  }
  unsigned long length(const Index& len, const Args&) const override { return len[0]; }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' The candidate covariance matrix
  //'
  //' Assembles the total covariance for `.selection_graph()` when sampling is integrated.
  //'
  //' @section Model and estimand of the candidate covariance matrix:
  //' `rmblockcov` returns the unselected covariance \eqn{M} conditional on
  //' retained effects, with sampling covariance `known` and integrated kernel
  //' terms `K` scaled by `w` and row SDs `sd`.
  //'
  //' @section Derivation:
  //' Adding covariances of independent sources and scaling both axes gives
  //' \deqn{M_{ij}=V_{ij}+\sum_q w_q s_{qi}s_{qj}K_{q,ij}.}
  //' A scalar SD gives `ws2` \eqn{=w_qs^2}. A common vector supplies all
  //' kernels, otherwise `per_kernel` selects the owning vector.
  //'
  //' @section What must not change:
  //' Keep the full matrix in column order. Signed basis terms can enter a
  //' valid covariance.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-mv-fastpaths.R`
  //' @noRd
  void evaluate(double* value, const Args& arg, const Index& len) const override {
    const int m = static_cast<int>(dim_of(len));
    const int M = static_cast<int>(len[1]);
    const std::size_t mm = static_cast<std::size_t>(m) * static_cast<std::size_t>(m);
    const double* known = arg[0];
    const double* w = arg[1];
    const double* K = arg[2];
    const double* sd = arg[3];
    const bool scalar_sd = (len[3] == 1);
    const bool per_kernel = (len[3] == static_cast<unsigned long>(m) * static_cast<unsigned long>(M));
    std::copy_n(known, mm, value);
    for (int q = 0; q < M; ++q) {
      const double wq = w[q];
      if (wq == 0.0) continue;
      const double* Kq = K + static_cast<std::size_t>(q) * mm;
      if (scalar_sd) {
        const double ws2 = wq * sd[0] * sd[0];
        if (ws2 == 0.0) continue;
        for (std::size_t idx = 0; idx < mm; ++idx) {
          if (Kq[idx] != 0.0) value[idx] += ws2 * Kq[idx];
        }
      } else {
        const double* sq = per_kernel ? (sd + static_cast<std::size_t>(q) * static_cast<std::size_t>(m)) : sd;
        for (int j = 0; j < m; ++j) {
          const double wsj = wq * sq[j];
          if (wsj == 0.0) continue;
          const std::size_t off = static_cast<std::size_t>(j) * static_cast<std::size_t>(m);
          for (int i = 0; i < m; ++i) {
            const double kij = Kq[off + static_cast<std::size_t>(i)];
            if (kij != 0.0) value[off + static_cast<std::size_t>(i)] += wsj * sq[i] * kij;
          }
        }
      }
    }
  }
};

// The heterogeneity SD under its Jeffreys prior (jeffreys.h), a scalar node.
class Jeffreys: public jags::VectorDist {
public:
  using VectorDist::VectorDist;
  bool isSupportFixed(std::vector<bool> const&) const override { return true; }
  unsigned long length(const Index&) const override { return 1; }
  void randomSample(double*, const Args&, const Index&, jags::RNG*) const override {
    throw std::runtime_error("The heterogeneity with an improper prior has no data or no start");
  }
  void support(double* lo, double* hi, const Args&, const Index&) const override {
    lo[0] = 0.0;
    hi[0] = infinity;
  }
protected:
  // See `JeffreysClustered::logDensity()` for the model and derivation.
  static double finish(double t, double trace, double rank) {
    const double value = jeffreys::log_density(t, trace, rank);
    return std::isfinite(value) ? value : -infinity;
  }
};

//   tau ~ drmjeffreys(variance[], amount[], share, group[])
class JeffreysClustered final: public Jeffreys {
public:
  JeffreysClustered(): Jeffreys("drmjeffreys", 4) {}
  bool checkParameterLength(const Index& len) const override {
    return len[0] > 0 && len[1] == len[0] && len[2] == 1 && len[3] == len[0];
  }
  bool checkParameterValue(const Args& p, const Index& len) const override {
    for (unsigned long i = 0; i < len[0]; ++i) {
      if (!(p[0][i] > 0.0 && p[1][i] >= 0.0 && std::isfinite(p[1][i]) && p[3][i] >= 1.0)) return false;
    }
    return p[2][0] >= 0.0 && p[2][0] <= 1.0;
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' The clustered Jeffreys prior
  //'
  //' Evaluates the `drmjeffreys` scale node written by `.jeffreys_code()`.
  //'
  //' @section Model and estimand of the clustered Jeffreys prior:
  //' For \eqn{t>0} (`x[0]`), conditional on relative variances `amount`
  //' \eqn{a_i} and share \eqn{\rho}, let \eqn{Y\sim N(\mu,M)} before selection.
  //' Within independent groups \eqn{M=V+T}, with diagonal sampling variance
  //' \eqn{V} and \eqn{T=t^2[(1-\rho)\operatorname{diag}(a)+\rho\sqrt a\sqrt a^\top]}.
  //' `drmjeffreys` returns the log Jeffreys prior scaled by \eqn{1/\sqrt{2r}},
  //' where \eqn{r} is the rank of the full random covariance.
  //'
  //' @section Derivation:
  //' 1. With \eqn{M'=2T/t}, the normal covariance score is half a centered
  //'    quadratic in a standard normal with matrix \eqn{M^{-1/2}M'M^{-1/2}}.
  //'    Each squared independent normal has variance two, so diagonalizing gives
  //' \deqn{I(t)=\tfrac12\operatorname{tr}[(M^{-1}M')^2]=2\operatorname{tr}[(M^{-1}T)^2]/t^2.}
  //' 2. For each group write \eqn{M=D+ll^\top} with \eqn{l=t\sqrt{\rho a}}.
  //'    The inverse update gives \eqn{M^{-1}T=I-M^{-1}V=W+uz^\top} with
  //'    \eqn{W=I-D^{-1}V}, \eqn{u=D^{-1}l}, \eqn{z=Vu/(1+l^\top u)}.
  //'    `jeffreys::clustered()` adds
  //'    \eqn{\operatorname{tr}(W^2)+2z^\top Wu+(z^\top u)^2} to `trace`.
  //' 3. `finish` returns \eqn{\tfrac12\log(\mathrm{trace}/r)-\log t}.
  //'    Positive relative scales give `n` directions except at share one,
  //'    where each group contributes one.
  //'
  //' @section What must not change:
  //' This improper prior has a common large-scale coefficient. Use the
  //' rank at the actual share, even at a point mass.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-jeffreys.R`
  //' @noRd
  double logDensity(const double* x, jags::PDFType, const Args& p, const Index& len) const override {
    if (!(x[0] > 0.0) || !std::isfinite(x[0])) return -infinity;
    const int n = static_cast<int>(len[0]), groups = static_cast<int>(*std::max_element(p[3], p[3] + n));
    return finish(x[0], jeffreys::clustered(x[0], p[0], p[1], p[2][0], p[3], n, groups), p[2][0] == 1.0 ? groups : n);
  }
};

//   tau ~ drmjeffreyscov(V[], K[], weight[], relative[], size[], rank)
// holds the full matrices of the blocks one after another, K by kernel within
// a block, and the relative SDs in the same order.
class JeffreysCov final: public Jeffreys {
public:
  JeffreysCov(): Jeffreys("drmjeffreyscov", 6) {}
  bool checkParameterLength(const Index& len) const override {
    return len[0] > 0 && len[2] > 0 && len[1] == len[0] * len[2] && len[3] > 0 && len[4] > 0 && len[5] == 1;
  }
  bool checkParameterValue(const Args& p, const Index& len) const override {
    double rows = 0.0, cells = 0.0;
    for (unsigned long h = 0; h < len[4]; ++h) { rows += p[4][h]; cells += p[4][h] * p[4][h]; }
    if (rows != static_cast<double>(len[3]) || cells != static_cast<double>(len[0]) || !(p[5][0] > 0.0)) return false;
    return std::all_of(p[2], p[2] + len[2], [](double w) { return std::isfinite(w); }) &&
           std::all_of(p[3], p[3] + len[3], [](double r) { return r >= 0.0 && std::isfinite(r); });
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' The block Jeffreys prior
  //'
  //' Evaluates the `drmjeffreyscov` scale node written by `.jeffreys_code()`.
  //'
  //' @section Model and estimand of the block Jeffreys prior:
  //' `drmjeffreyscov` returns the conditional log prior of scale \eqn{t>0}
  //' in the pre-selection Gaussian model \eqn{M=V+T}, \eqn{T=t^2S}, holding
  //' shares, correlations and relative SDs fixed. With \eqn{r=\operatorname{rank}(S)}
  //' its density is \eqn{\sqrt{\operatorname{tr}[(M^{-1}T)^2]/r}/t} by
  //' `JeffreysClustered::logDensity()`.
  //'
  //' @section Derivation:
  //' 1. For each block in `.jeffreys_code()` form `S` by summing `K` with
  //'    coefficients `p[2]` and multiplying both axes by `relative`.
  //' 2. With \eqn{M=LL^\top}, cyclic permutation in the trace gives
  //'    \eqn{\operatorname{tr}[(M^{-1}T)^2]=\|L^{-1}TL^{-\top}\|_F^2}.
  //'    `jeffreys::dense()` obtains this sum of squares by triangular solves.
  //' 3. Sum `trace` across blocks, then `finish` returns
  //'    \eqn{\tfrac12\log(\mathrm{trace}/r)-\log t} with rank `p[5][0]`.
  //'
  //' @section What must not change:
  //' Use one rank and one logarithm for the whole model.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-jeffreys.R`
  //' @noRd
  double logDensity(const double* x, jags::PDFType, const Args& p, const Index& len) const override {
    if (!(x[0] > 0.0) || !std::isfinite(x[0])) return -infinity;
    const double *V = p[0], *K = p[1], *relative = p[3];
    Vec S, work;
    double trace = 0.0;
    for (unsigned long h = 0; h < len[4]; ++h) {
      const int m = static_cast<int>(p[4][h]);
      const std::size_t mm = static_cast<std::size_t>(m) * m;
      S.assign(mm, 0.0);
      for (unsigned long q = 0; q < len[2]; ++q, K += mm) {
        if (p[2][q] != 0.0) for (std::size_t i = 0; i < mm; ++i) S[i] += p[2][q] * K[i];
      }
      for (int j = 0; j < m; ++j) for (int i = 0; i < m; ++i) S[i + m * j] *= relative[i] * relative[j];
      trace += jeffreys::dense(x[0], V, S.data(), m, work);
      V += mm;
      relative += m;
    }
    return finish(x[0], trace, p[5][0]);
  }
};

class PairRepetitions final: public jags::VectorDist {
public:
  PairRepetitions(): VectorDist("drmpairs", 4) {}
  bool isSupportFixed(std::vector<bool> const&) const override { return true; }
  bool checkParameterLength(const Index& len) const override {
    return len[0] == 1 && len[1] == 1 && len[2] == 1 && len[3] >= 6 && len[3] % 3 == 0;
  }
  bool checkParameterValue(const Args& p, const Index&) const override {
    return std::isfinite(p[0][0]) && std::isfinite(p[1][0]) && p[1][0] >= 0 && std::isfinite(p[2][0]);
  }
  unsigned long length(const Index&) const override { return 1; }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Additional repetitions of a pair of counts
  //'
  //' `.compile()` adds this `drmpairs` factor for each pair with a weight other than one.
  //'
  //' @section Model and estimand of the additional repetitions:
  //' Let \eqn{f_1f_2} be the two arm masses given the midpoint \eqn{M} and the
  //' log ratio \eqn{D}, as in `.pair_log_rows()`. Each repetition has its own
  //' \eqn{M} and its own \eqn{D\sim N(c,u^2)}, and all share the mean `p[0]`,
  //' which includes the cluster effect, and the within SD `p[1]`. With
  //' \eqn{e=w-1} additional repetitions (`p[2]`) return
  //' \deqn{e\log E_{M,D}[f_1f_2].}
  //'
  //' @section Derivation:
  //' 1. The graph keeps one repetition with sampled \eqn{(M,D)}. Integrating
  //'    it gives \eqn{E[f_1f_2]}, so with this factor the row contributes
  //'    \eqn{E[f_1f_2]^w} to the posterior of the shared parameters. Given
  //'    these, the sampled pair has the posterior of one repetition.
  //' 2. \eqn{l(d)=\log E_M[f_1f_2\mid D=d]} depends on the data and the
  //'    midpoint prior only. `p[3]` holds its knots, values and slopes from
  //'    `.pair_profile()`, so each update needs
  //'    \deqn{\log\int\exp[l(d)]\,N(d;c,u^2)\,dd.}
  //'    `pair_profile_integral()` returns it.
  //'
  //' @section What must not change:
  //' The exponent applies after both integrals. It is negative for weights
  //' below one, where the total exponent \eqn{w} is still positive.
  //'
  //' @section Decisions:
  //' `2026-12-31-weights-repeat-estimate-effects`
  //'
  //' @section Checks:
  //' `tests/testthat/test-count-weights.R`
  //' @noRd
  double logDensity(const double*, jags::PDFType, const Args& p, const Index& len) const override {
    return p[2][0] * rm::pair_profile_integral(rm::PairProfile{p[3], static_cast<int>(len[3] / 3)}, p[0][0], p[1][0]);
  }
  void randomSample(double*, const Args&, const Index&, jags::RNG*) const override {
    throw std::logic_error("drmpairs requires observed outcomes");
  }
  void support(double* lo, double* hi, const Args&, const Index&) const override {
    lo[0] = -infinity;
    hi[0] = infinity;
  }
};

class SelectedRepetitions final: public jags::VectorDist {
public:
  SelectedRepetitions(): VectorDist("drmselrepeat", 8) {}
  bool isSupportFixed(std::vector<bool> const&) const override { return true; }
  bool checkParameterLength(const Index& len) const override {
    for (int j = 0; j < 8; ++j) if (j != 4 && j != 5 && len[j] != 1) return false;
    return len[4] >= 1 && len[5] == len[4] + 1;
  }
  bool checkParameterValue(const Args& p, const Index& len) const override {
    bool any = false;
    for (unsigned long b = 0; b < len[5]; ++b) {
      if (!std::isfinite(p[5][b]) || p[5][b] < 0.0) return false;
      any = any || p[5][b] > 0.0;
    }
    return any && std::isfinite(p[0][0]) && std::isfinite(p[1][0]) && p[1][0] >= 0.0 && std::isfinite(p[2][0]) && p[2][0] > 0.0 &&
           std::isfinite(p[3][0]) && p[3][0] > 0.0 && p[6][0] >= 0.0 && p[6][0] <= static_cast<double>(len[5]) && std::isfinite(p[7][0]);
  }
  unsigned long length(const Index&) const override { return 1; }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Additional repetitions of a selected estimate
  //'
  //' `.selection_graph()` adds this `drmselrepeat` factor for each weighted estimate if publication conditions on its estimate-level effect.
  //'
  //' @section Model and estimand of the additional selected repetitions:
  //' A weight \eqn{w} counts the estimate as \eqn{w} repetitions with their own estimate-level effects. Let \eqn{L} be the density
  //' of one of them with this effect integrated out, as in `selected_repetition()`. At the signed mean `p[0]`, which includes the
  //' other retained effects and the bias shift, effect SD `p[1]`, sampling precision `p[2]` and SE `p[3]` return
  //' \deqn{(w-1)\log L.}
  //'
  //' @section Derivation:
  //' The graph samples the effect of one repetition, whose `drmunisel` factor integrates to \eqn{L} over that effect. With this factor the
  //' estimate contributes \eqn{L^w} to the posterior of the shared parameters, and the sampled effect has the posterior of one repetition.
  //' `p[6]` is the bin of the outcome or zero for an exempt estimate, `p[7]` is \eqn{w-1}.
  //'
  //' @section What must not change:
  //' The exponent applies after the integral. It is negative for weights below one, where the total exponent \eqn{w} is still positive.
  //'
  //' @section Decisions:
  //' `2026-12-31-weights-repeat-estimate-effects`
  //'
  //' @section Checks:
  //' `tests/testthat/test-selection-weights.R`
  //' @noRd
  double logDensity(const double* x, jags::PDFType, const Args& p, const Index& len) const override {
    ActiveCuts ac;
    ac.build(p[4], p[5], static_cast<int>(len[5]));
    const int bin = static_cast<int>(p[6][0]);
    const double value = rm::selected_repetition(x[0], p[0][0], p[1][0] * p[1][0], 1.0 / p[2][0], p[3][0], bin > 0 ? p[5][bin - 1] : 1.0, ac, bin > 0);
    return value == -infinity ? value : p[7][0] * value;
  }
  void randomSample(double*, const Args&, const Index&, jags::RNG*) const override {
    throw std::logic_error("drmselrepeat requires observed outcomes");
  }
  void support(double* lo, double* hi, const Args&, const Index&) const override {
    lo[0] = -infinity;
    hi[0] = infinity;
  }
};

class Module final: public jags::Module {
public:
  Module(): jags::Module("RoBMA") {
    insert(new Selected);
    insert(new Selected(true));
    insert(new UniSelected);
    insert(new MvEig2);
    insert(new MvGrouped);
    insert(new MvTree);
    insert(new MvChol);
    insert(new Project);
    insert(new BlockChol);
    insert(new BlockCovChol);
    insert(new BlockCov);
    insert(new ApplyChol);
    insert(new JeffreysClustered);
    insert(new JeffreysCov);
    insert(new PairRepetitions);
    insert(new SelectedRepetitions);
  }
  ~Module() override {
    unload();
    for(auto f:functions()) delete f;
    for(auto d:distributions()) delete d;
  }
};
Module module;
} // namespace

// The logarithm of the factor h of the prior h / tau per draw (jeffreys.h)
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The clustered Jeffreys replay factor
//'
//' Supplies the scale-dependent correction for bridge and conditional evaluations.
//'
//' @section Model and estimand of the clustered Jeffreys replay factor:
//' For each draw `.jeffreys_factor()` needs only \eqn{\log h} in the
//' pre-selection prior \eqn{h/t} of `JeffreysClustered::logDensity()`,
//' conditional on share and row scales.
//'
//' @section Derivation:
//' Set `amount` to squared row SDs including the common scale. This preserves
//' \eqn{T} at unit argument to `jeffreys::clustered()`. Then
//' `jeffreys::log_density()` at one gives
//' \eqn{\log h=\tfrac12\log(\operatorname{tr}[(M^{-1}T)^2]/r)}.
//'
//' @section What must not change:
//' The reciprocal prior already supplies \eqn{1/t}. Retain the group rank at share one.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-jeffreys.R`
//' @noRd
extern "C" SEXP rm_jeffreys(SEXP tau_s, SEXP variance_s, SEXP share_s, SEXP group_s) {
  const int S = Rf_nrows(tau_s), n = Rf_ncols(tau_s);
  if (Rf_length(variance_s) != n || Rf_length(group_s) != n || Rf_length(share_s) != S) Rf_error("Invalid arguments to rm_jeffreys.");
  SEXP out = PROTECT(Rf_allocVector(REALSXP, S));
  {
    Vec amount(n);
    const double* group = REAL(group_s);
    const int groups = static_cast<int>(*std::max_element(group, group + n));
    for (int s = 0; s < S; ++s) {
      for (int i = 0; i < n; ++i) {
        const double t = REAL(tau_s)[s + static_cast<std::size_t>(i) * S];
        amount[i] = t * t;
      }
      const double share = REAL(share_s)[s];
      REAL(out)[s] = jeffreys::log_density(1.0, jeffreys::clustered(1.0, REAL(variance_s), amount.data(), share, group, n, groups),
                                           share == 1.0 ? groups : n);
    }
  }
  UNPROTECT(1);
  return out;
}

// Element updates of one factorization for drmmv_tree, or NA above the limit.
extern "C" SEXP rm_tree_work(SEXP study_s, SEXP tip_s, SEXP parent_s, SEXP limit_s) {
  double work = NA_REAL;
  {
    auto index = [](SEXP x) {
      std::vector<int> out(INTEGER(x), INTEGER(x) + Rf_length(x));
      for (int& i : out) --i;
      return out;
    };
    const std::vector<int> study = index(study_s), tip = index(tip_s), parent = index(parent_s);
    SparseLDL matrix;
    const int nodes = static_cast<int>(parent.size() + 1 + *std::max_element(study.begin(), study.end()));
    if (matrix.analyze(nodes, MvTree::pattern(study, tip, parent), REAL(limit_s)[0], false)) work = matrix.work;
  }
  return Rf_ScalarReal(work);
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The selection proposal score
//'
//' Adapts the proposal normalizer of `Event::proposal()` to the BayesTools sampler.
//'
//' @section Model and estimand of the selection proposal score:
//' For the selected Gaussian block in `Selected::logDensity()`, the proposal
//' hook returns a log score with the same observation density and weight
//' but a possibly approximate normalizer \eqn{\widetilde Z}. BayesTools
//' `eval_likelihood()` supplies the child value, graph parents and grid.
//'
//' @section Derivation:
//' 1. Recover the mean, total covariance and event from `parents`. The extra
//'    parents in the conditioned case give the retained-error construction
//'    in `Event::evaluate()`. Use the same candidate parameters \eqn{a,C}.
//' 2. Pass the grid spacings and rule budget to `Event::proposal_logpdf()`.
//'    Replacing only the normalizer gives `out_log_density`
//' \deqn{\log\phi_S(y-m)+\log H(y)-\log\widetilde Z(a,C).}
//' 3. An exact bypass uses \eqn{\widetilde Z=Z}. Otherwise round inputs and
//'    limit the integration rules. A nonfinite result or caught domain or
//'    runtime error sets \eqn{\log\widetilde Z=0} for that event and leaves
//'    `used_surrogate` set.
//'
//' @section What must not change:
//' The proposal approximation requires target correction. Never use it
//' as the fitted likelihood.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-corrected-sampler.R`
//' * `tests/testthat/test-mv-fastpaths.R`
//' @noRd
extern "C" bt_status_t rm_eval_selection_proposal(
    void* /*user_data*/,
    const double* value,
    int64_t value_len,
    const double* const* parents,
    const int64_t* parent_lens,
    int32_t n_parents,
    bt_proposal_grid_v1* grid,
    double* out_log_density,
    bt_error_v1* err) noexcept {
  return bt::guard_abi(err, [&]() {
    if (!value || value_len <= 0 || !parents || !parent_lens || !grid || !out_log_density ||
        (n_parents != 9 && n_parents != 12)) {
      throw bt::Error(BT_ERR_INVALID_ARGUMENT, "Invalid selection proposal hook arguments.");
    }
    // Older runtimes can still request ordinary proposals through the
    // original prefix. Only paired proposals require the exchange tail.
    if (grid->struct_size < offsetof(bt_proposal_grid_v1, exchange)) {
      throw bt::Error(BT_ERR_ABI_MISMATCH, "Incompatible BayesTools proposal grid ABI.");
    }
    const bool paired_grid = grid->struct_size >=
      offsetof(bt_proposal_grid_v1, pair) + sizeof(grid->pair);
    Args p;
    Index len;
    p.reserve(static_cast<std::size_t>(n_parents));
    len.reserve(static_cast<std::size_t>(n_parents));
    for (int32_t k = 0; k < n_parents; ++k) {
      if (!parents[k] || parent_lens[k] <= 0) {
        throw bt::Error(BT_ERR_INVALID_ARGUMENT, "Invalid selection proposal parent vector.");
      }
      p.push_back(parents[k]);
      len.push_back(static_cast<unsigned long>(parent_lens[k]));
    }
    if (!SelectionArgs::check_lengths(len) ||
        static_cast<unsigned long>(value_len) != len[arg_idx(SelectionArg::kMean)]) {
      throw bt::Error(BT_ERR_DIMENSION_MISMATCH, "Selection proposal hook parameter length mismatch.");
    }
    if (!SelectionArgs::check_values(p, len)) {
      *out_log_density = -infinity;
      return;
    }
    const SelectionArgs sa = SelectionArgs::from_args(p);
    const Event event{static_cast<int>(len[arg_idx(SelectionArg::kMean)]),
                      static_cast<int>(len[arg_idx(SelectionArg::kWeights)]), sa};
    rm::Surrogate request{{grid->mean_step, grid->var_step, grid->log_weight_step, grid->max_rules}};
    request.exchange = paired_grid && grid->exchange != 0;
    const double result = event.proposal_logpdf(value, sa, request);
    if (request.used) grid->used_surrogate = 1;
    *out_log_density = result;
    if (paired_grid && grid->pair && std::isfinite(result)) {
      auto& pair = *grid->pair;
      if (pair.struct_size < sizeof(bt_exchange_request_v1) || !pair.previous || !pair.rng ||
          !pair.uniform || !pair.normal) {
        throw bt::Error(BT_ERR_ABI_MISMATCH, "Invalid BayesTools exchange request.");
      }
      pair.simulated = 0;
      if (request.used || pair.previous_used_surrogate) {
        const Args previous(pair.previous, pair.previous + n_parents);
        const auto from = SelectionArgs::from_args(previous);
        pair.correction = exchange_correction(value, event, sa, from, result, pair);
      }
    }
  });
}

