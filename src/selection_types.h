#ifndef ROBMA_SELECTION_TYPES_H
#define ROBMA_SELECTION_TYPES_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>
#include <JRmath.h>

namespace rm::sel {

// Positional slots of drmselected (9 args) and drmconditioned (12 args).
enum class SelectionArg : std::size_t {
  kMean = 0,
  kCov = 1,
  kSe = 2,
  kCuts = 3,
  kWeights = 4,
  kRank = 5,
  kRegion = 6,
  kOpt = 7,
  kReflected = 8,
  kKnownV = 9,
  kInnerCov = 10,
  kInnov = 11,
  kCountUnconditioned = 9,
  kCountConditioned = 12
};

// Positional slots of the selection options vector `opt`.
enum class SelectionOpt : std::size_t {
  kSign = 0,
  kMode = 1,
  kInitPoints = 2,
  kMaxPoints = 3,
  kScrambles = 4,
  kRelTol = 5,
  kSeed = 6,
  kPubGroupsOffset = 7
};

enum class PublicationMode : int {
  kIndependent = 0,
  kBestSingle = 1,
  kBestGrouped = 2,
  kIndependentGrouped = 3
};

inline constexpr std::size_t arg_idx(SelectionArg a) {
  return static_cast<std::size_t>(a);
}

inline constexpr std::size_t opt_idx(SelectionOpt o) {
  return static_cast<std::size_t>(o);
}

using Vec = std::vector<double>;
using Index = std::vector<unsigned long>;
using Args = std::vector<const double *>;
constexpr double pi = 3.14159265358979323846;
constexpr double kInvSqrt2 = 0.70710678118654752440084436210485;
constexpr double infinity = std::numeric_limits<double>::infinity();

// See `eval_active_row()` for the model and derivation.
inline double cdf(double x) { return .5 * std::erfc(-x * kInvSqrt2); }
// See `eval_active_row()` for the model and derivation.
inline double mass(double lo, double hi) {
  return lo > 0 ? cdf(-lo) - cdf(-hi) : cdf(hi) - cdf(lo);
}
// See `eval_active_row()` for the model and derivation.
inline double phi(double x) { return std::exp(-.5*x*x) / std::sqrt(2*pi); }

// See `eval_active_row()` for the model and derivation.
inline double log_phi_interval(double lo, double hi) {
  // Exact log(Phi(hi) - Phi(lo)) for lo < hi without catastrophic underflow.
  if (lo > 0.0) {
    const double lp_lo = pnorm5(-lo, 0.0, 1.0, 1, 1);
    const double lp_hi = pnorm5(-hi, 0.0, 1.0, 1, 1);
    const double diff = lp_hi - lp_lo;
    if (diff >= 0.0) return -infinity;
    return lp_lo + std::log(-std::expm1(diff));
  }
  const double lp_hi = pnorm5(hi, 0.0, 1.0, 1, 1);
  const double lp_lo = pnorm5(lo, 0.0, 1.0, 1, 1);
  const double diff = lp_lo - lp_hi;
  if (diff >= 0.0) return -infinity;
  return lp_hi + std::log(-std::expm1(diff));
}

struct ActiveCuts {
  int n_cuts = 0;
  double cuts_s[16];
  double w_s[17];
  Vec cuts_h, w_h;
  double* cuts = cuts_s;
  double* w = w_s;
  // See `eval_active_row()` for the model and derivation.
  void build(const double* raw_cuts, const double* raw_w, int bins) {
    if (bins > 17) {
      cuts_h.resize(static_cast<std::size_t>(bins - 1));
      w_h.resize(static_cast<std::size_t>(bins));
      cuts = cuts_h.data();
      w = w_h.data();
    } else {
      cuts = cuts_s;
      w = w_s;
    }
    int k = 0;
    w[0] = raw_w[0];
    for (int j = 0; j < bins - 1; ++j) {
      if (raw_w[j + 1] != w[k]) {
        cuts[k] = raw_cuts[j];
        w[++k] = raw_w[j + 1];
      }
    }
    n_cuts = k;
  }
};

// MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
// BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
// same quantities.
//' Mean weight of one Gaussian row
//'
//' Used by `Event::conditional_ac()` and the factor rules.
//'
//' @section Model and estimand of a Gaussian step weight:
//' For a signed candidate \eqn{X\sim N(m,d^2)}, \eqn{d>0}, and sampling SE
//' \eqn{s}, partition the line by descending cuts \eqn{c_0=\infty,\ldots,c_{K+1}=-\infty}.
//' Bin \eqn{j=0,\ldots,K} has weight \eqn{w_j}. The target is
//' \deqn{E[w(X)]=\sum_{j=0}^K w_j\int_{s c_{j+1}}^{s c_j}\frac1d\varphi((x-m)/d)\,dx.}
//'
//' @section Derivation:
//' 1. `ActiveCuts::build` joins adjacent identical weights by additivity.
//'    Put \eqn{z=(x-m)/d}, so \eqn{dx=d\,dz}. With
//'    \eqn{t_j=(s c_j-m)/d}, each mass is
//'    \deqn{p_j=\Phi(t_j)-\Phi(t_{j+1})=\Phi(-t_{j+1})-\Phi(-t_j).}
//'    Use the latter in the upper tail. `cdf` uses
//'    \eqn{\Phi(t)=\operatorname{erfc}(-t/\sqrt2)/2}.
//' 2. `acc` adds \eqn{w_jp_j}. A constant returns directly. With one cut,
//'    add the smaller weight to the difference times the probability of
//'    the heavier side, \eqn{\Phi(\pm\mathrm{zc})}, with `zc` equal to \eqn{-t_1}.
//' 3. `log_eval_active_row` skips zero weights. For log tails \eqn{a>b},
//'    `log_phi_interval` uses \eqn{a+\log[-\operatorname{expm1}(b-a)]}.
//'    With \eqn{l_j=\log w_j+\log p_j} and `max_lt` \eqn{=M=\max l_j}, return
//'    \deqn{M+\log\sum_j\exp(l_j-M).}
//'
//' @section What must not change:
//' Keep both tails and use the sampling SE for the thresholds even when the candidate SD differs.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-maths-m2.R`
//' * `tests/testthat/test-mv-fastpaths.R`
//'
//' @param center Signed conditional mean.
//' @param se_i Sampling SE.
//' @param sdi Conditional SD.
//' @param ac Cuts and adjacent weights after merging.
//' @return Mean relative weight. The log variant returns its logarithm.
//' @name eval_active_row
//' @noRd
inline double eval_active_row(double center, double se_i, double sdi, const ActiveCuts& ac) {
  const int K = ac.n_cuts;
  if (K == 0) return ac.w[0];
  if (K == 1) {
    const double zc = (center - ac.cuts[0] * se_i) / sdi;
    return ac.w[0] >= ac.w[1]
        ? ac.w[1] + (ac.w[0] - ac.w[1]) * cdf(zc)
        : ac.w[0] + (ac.w[1] - ac.w[0]) * cdf(-zc);
  }
  const double inv_sd = 1.0 / sdi;
  const double z0 = (ac.cuts[0] * se_i - center) * inv_sd;
  double sf_prev, cdf_prev;
  if (z0 > 0.0) { sf_prev = 0.5 * std::erfc(z0 * kInvSqrt2); cdf_prev = 1.0 - sf_prev; }
  else { cdf_prev = 0.5 * std::erfc(-z0 * kInvSqrt2); sf_prev = 1.0 - cdf_prev; }
  double acc = ac.w[0] * sf_prev;
  for (int c = 1; c < K; ++c) {
    const double zc = (ac.cuts[c] * se_i - center) * inv_sd;
    double sf_c, cdf_c;
    if (zc > 0.0) { sf_c = 0.5 * std::erfc(zc * kInvSqrt2); cdf_c = 1.0 - sf_c; }
    else { cdf_c = 0.5 * std::erfc(-zc * kInvSqrt2); sf_c = 1.0 - cdf_c; }
    const double p = (zc > 0.0) ? (sf_c - sf_prev) : (cdf_prev - cdf_c);
    if (p > 0.0) acc += ac.w[c] * p;
    sf_prev = sf_c;
    cdf_prev = cdf_c;
  }
  acc += ac.w[K] * cdf_prev;
  return acc;
}

// See `eval_active_row()` for the model and derivation.
inline double log_eval_active_row(double center, double se_i, double sdi, const ActiveCuts& ac) {
  const int K = ac.n_cuts;
  if (K == 0) return ac.w[0] > 0.0 ? std::log(ac.w[0]) : -infinity;
  const double inv_sd = 1.0 / sdi;
  double lt_s[17];
  Vec lt_h;
  double* lt = (K + 1 <= 17) ? lt_s : (lt_h.resize(static_cast<std::size_t>(K + 1)), lt_h.data());
  double max_lt = -infinity;
  for (int b = 0; b <= K; ++b) {
    if (!(ac.w[b] > 0.0)) { lt[b] = -infinity; continue; }
    double lp;
    if (b == 0) {
      const double z0 = (ac.cuts[0] * se_i - center) * inv_sd;
      lp = pnorm5(-z0, 0.0, 1.0, 1, 1);
    } else if (b == K) {
      const double zc = (ac.cuts[K - 1] * se_i - center) * inv_sd;
      lp = pnorm5(zc, 0.0, 1.0, 1, 1);
    } else {
      const double z_hi = (ac.cuts[b - 1] * se_i - center) * inv_sd;
      const double z_lo = (ac.cuts[b] * se_i - center) * inv_sd;
      lp = log_phi_interval(z_lo, z_hi);
    }
    lt[b] = std::log(ac.w[b]) + lp;
    if (lt[b] > max_lt) max_lt = lt[b];
  }
  if (!std::isfinite(max_lt)) return -infinity;
  double s_exp = 0.0;
  for (int b = 0; b <= K; ++b) {
    if (std::isfinite(lt[b])) s_exp += std::exp(lt[b] - max_lt);
  }
  return max_lt + std::log(s_exp);
}

struct Gaussian {
  int n;
  Vec L;
  // See `Gaussian::logpdf()` for the model and derivation.
  explicit Gaussian(int d, const double *v, bool singular=false) : n(d), L(n*n) {
    const double eps = 64.0 * n * std::numeric_limits<double>::epsilon();
    for (int i = 0; i < n; ++i) {
      const double di = v[i * n + i];
      if (!std::isfinite(di) || di < 0.0) throw std::domain_error("Singular Gaussian sampling block");
      const double sdi = std::sqrt(di);
      for (int j = 0; j < i; ++j) {
        const double dj = v[j * n + j];
        const double vij = v[i + n * j], vji = v[j + n * i];
        if (!std::isfinite(vij) || !std::isfinite(vji) ||
            std::abs(vij - vji) > eps * sdi * std::sqrt(dj)) {
          throw std::domain_error("Asymmetric Gaussian sampling block");
        }
      }
    }
    for (int i=0; i<n; ++i) for (int j=0; j<=i; ++j) {
      double z=v[i+n*j];
      for (int k=0; k<j; ++k) z -= L[i*n+k]*L[j*n+k];
      if (j==i) {
        double tol=eps*v[i*n+i];
        if(singular && std::abs(z)<=tol) L[i*n+i]=0.;
        else if (!(z>tol)) throw std::domain_error("Singular Gaussian sampling block");
        else L[i*n+i]=std::sqrt(z);
      } else if (L[j*n+j]>0) L[i*n+j]=z/L[j*n+j];
      else if(std::abs(z)>eps*std::sqrt(v[i*n+i])*std::sqrt(v[j*n+j]))
        throw std::domain_error("Inconsistent zero conditional variance");
    }
  }
  // See `Gaussian::logpdf()` for the model and derivation.
  Vec transform(const double *z) const {
    Vec out(n);
    for(int i=0;i<n;++i) for(int j=0;j<=i;++j) out[i]+=L[i*n+j]*z[j];
    return out;
  }
  // See `Gaussian::logpdf()` for the model and derivation.
  Vec solve(Vec x) const {
    for(int i=0;i<n;++i) {
      for(int j=0;j<i;++j) x[i]-=L[i*n+j]*x[j];
      x[i]/=L[i*n+i];
    }
    for(int i=n-1;i>=0;--i) {
      for(int j=n-1;j>i;--j) x[i]-=L[j*n+i]*x[j];
      x[i]/=L[i*n+i];
    }
    return x;
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
  // BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
  // same quantities.
  //' Joint Gaussian density from a triangular factor
  //'
  //' Base density for `Event::evaluate()` and `Event::logpdf()`.
  //'
  //' @section Model and estimand of the unselected block density:
  //' For \eqn{Y\sim N_n(\mu,V)} with positive definite \eqn{V}, compute
  //' \deqn{\log f(y)=-\tfrac12[n\log(2\pi)+\log|V|+(y-\mu)^\top V^{-1}(y-\mu)].}
  //'
  //' @section Derivation:
  //' 1. Solve \eqn{V=LL^\top} by columns within each row. Subtract earlier
  //'    products from \eqn{V_{ij}}. The remainder is \eqn{L_{ij}L_{jj}},
  //'    so take a square root on the diagonal and divide off it elsewhere.
  //' 2. `transform` maps independent standard normals to \eqn{Lz}.
  //'    Solve \eqn{Lz=y-\mu} forward. The inverse Jacobian is
  //'    \eqn{1/\prod_i L_{ii}}, giving `out`
  //'    \deqn{-n\log(2\pi)/2-\sum_i[\log L_{ii}+z_i^2/2].}
  //' 3. `solve` additionally solves \eqn{L^\top b=z} backwards to obtain
  //'    \eqn{b=V^{-1}(y-\mu)} for Gaussian conditioning.
  //'
  //' @section What must not change:
  //' The singular option permits zero pivots for candidate generation. Only a nonsingular factor supports this density or solve.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-maths-m2.R`
  //' * `tests/testthat/test-selection-grouped.R`
  //'
  //' @param y Observed vector.
  //' @param mu Mean vector.
  //' @return Joint log density.
  //' @name Gaussian::logpdf
  //' @noRd
  double logpdf(const double *y, const double *mu) const {
    Vec z(n);
    double out=-.5*n*std::log(2*pi);
    for (int i=0; i<n; ++i) {
      double v=y[i]-mu[i];
      for (int j=0;j<i;++j) v-=L[i*n+j]*z[j];
      z[i]=v/L[i*n+i];
      out-=std::log(L[i*n+i])+.5*z[i]*z[i];
    }
    return out;
  }
};

// Independent random shifts per replicate. Reusing the identical design
// for every parameter proposal makes the fitted density deterministic.
// See `Event::dense()` for the model and derivation.
inline double shift(std::uint64_t x) {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x^(x>>30))*0xbf58476d1ce4e5b9ULL;
  x = (x^(x>>27))*0x94d049bb133111ebULL;
  return (double((x^(x>>31))>>12)+.5)/4503599627370496.;
}
// See `Event::dense()` for the model and derivation.
inline double radical(int k,int base) {
  double s=0, b=1.;
  while (k>0) { b/=base; s+=b*(k%base); k/=base; }
  return s;
}
// See `Event::dense()` for the model and derivation.
inline std::vector<int> bases(int n) {
  std::vector<int> p;
  for (int q=2; int(p.size())<n; ++q) {
    bool prime=true;
    for (int h:p) {
      if (h>q/h) break;
      if (!(q%h)) { prime=false; break; }
    }
    if (prime) p.push_back(q);
  }
  return p;
}


struct SelectionArgs {
  const double* mean = nullptr;
  const double* cov = nullptr;
  const double* se = nullptr;
  const double* cuts = nullptr;
  const double* weights = nullptr;
  const double* rank = nullptr;
  const double* region = nullptr;
  const double* opt = nullptr;
  const double* reflected = nullptr;
  const double* known_v = nullptr;
  const double* inner_cov = nullptr;
  const double* innov = nullptr;
  bool conditioned = false;

  static SelectionArgs from_args(const Args& p) {
    if (p.size() != arg_idx(SelectionArg::kCountUnconditioned) &&
        p.size() != arg_idx(SelectionArg::kCountConditioned)) {
      throw std::invalid_argument("Invalid selection parameter count");
    }
    SelectionArgs out;
    out.mean = p[arg_idx(SelectionArg::kMean)];
    out.cov = p[arg_idx(SelectionArg::kCov)];
    out.se = p[arg_idx(SelectionArg::kSe)];
    out.cuts = p[arg_idx(SelectionArg::kCuts)];
    out.weights = p[arg_idx(SelectionArg::kWeights)];
    out.rank = p[arg_idx(SelectionArg::kRank)];
    out.region = p[arg_idx(SelectionArg::kRegion)];
    out.opt = p[arg_idx(SelectionArg::kOpt)];
    out.reflected = p[arg_idx(SelectionArg::kReflected)];
    out.conditioned = (p.size() == arg_idx(SelectionArg::kCountConditioned));
    if (out.conditioned) {
      out.known_v = p[arg_idx(SelectionArg::kKnownV)];
      out.inner_cov = p[arg_idx(SelectionArg::kInnerCov)];
      out.innov = p[arg_idx(SelectionArg::kInnov)];
    }
    return out;
  }

  static bool check_lengths(const Index& len) {
    const bool uncond = (len.size() == arg_idx(SelectionArg::kCountUnconditioned));
    const bool cond = (len.size() == arg_idx(SelectionArg::kCountConditioned) &&
                       len[arg_idx(SelectionArg::kKnownV)] == len[arg_idx(SelectionArg::kCov)] &&
                       len[arg_idx(SelectionArg::kInnerCov)] == len[arg_idx(SelectionArg::kCov)] &&
                       len[arg_idx(SelectionArg::kInnov)] == 2 * len[arg_idx(SelectionArg::kMean)]);
    if (!uncond && !cond) return false;
    const unsigned long n = len[arg_idx(SelectionArg::kMean)];
    const unsigned long bins = len[arg_idx(SelectionArg::kWeights)];
    const unsigned long n_cuts = len[arg_idx(SelectionArg::kCuts)];
    const unsigned long n_opt = len[arg_idx(SelectionArg::kOpt)];
    return n > 0 &&
           len[arg_idx(SelectionArg::kCov)] == n * n &&
           len[arg_idx(SelectionArg::kSe)] == n &&
           bins >= 2 &&
           n_cuts + 1 == bins &&
           len[arg_idx(SelectionArg::kRank)] == bins &&
           len[arg_idx(SelectionArg::kRegion)] == n &&
           (n_opt == opt_idx(SelectionOpt::kPubGroupsOffset) ||
            n_opt == opt_idx(SelectionOpt::kPubGroupsOffset) + n) &&
           len[arg_idx(SelectionArg::kReflected)] == n_cuts;
  }

  static bool check_values(const Args& p, const Index& len) {
    const double sgn = p[arg_idx(SelectionArg::kOpt)][opt_idx(SelectionOpt::kSign)];
    if (sgn != -1.0 && sgn != 1.0) return false;
    const double mode = p[arg_idx(SelectionArg::kOpt)][opt_idx(SelectionOpt::kMode)];
    if (mode != 0.0 && mode != 1.0 && mode != 2.0 && mode != 3.0) return false;
    const unsigned long width = opt_idx(SelectionOpt::kPubGroupsOffset) +
                                (mode >= static_cast<double>(PublicationMode::kBestGrouped)
                                     ? len[arg_idx(SelectionArg::kMean)]
                                     : 0UL);
    if (len[arg_idx(SelectionArg::kOpt)] != width) return false;
    for (std::size_t k = 0; k < len.size(); ++k) {
      for (unsigned long i = 0; i < len[k]; ++i) {
        if (!std::isfinite(p[k][i])) return false;
      }
    }
    const double* refl = p[arg_idx(SelectionArg::kReflected)];
    for (unsigned long i = 0; i < len[arg_idx(SelectionArg::kReflected)]; ++i) {
      if (refl[i] != 0. && refl[i] != 1.) return false;
    }
    return true;
  }
};

} // namespace rm::sel

#endif // ROBMA_SELECTION_TYPES_H
