// Vectorized C++20 post-fit kernels for multivariate Gaussian log-likelihoods,
// LOO/predictive moments, block-diagonal GLS diagnostics, predictive mixture
// quantiles, and univariate normal/selection log-likelihoods.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Random.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#include "jeffreys.h"

namespace {

constexpr double kLog2Pi = 1.83787706640934548356;
constexpr double kInvSqrt2 = 0.70710678118654752440084436210485;
constexpr double kInvSqrt2Pi = 0.39894228040143267793994605993438;

// Accurate log(Phi(z)) for z <= 0 (or log(1 - Phi(z)) for z >= 0, pass -|z|).
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' A small normal tail
//'
//' Keeps small opposing tails comparable during mixture inversion.
//'
//' @section Model and estimand of a small normal tail:
//' For \eqn{a=-\mathrm{z\_neg}\ge0} return an approximation to
//' \eqn{\log P(Z\le-a)} for standard normal \eqn{Z}.
//'
//' @section Derivation:
//' 1. Symmetry gives \eqn{\Phi(-a)=\operatorname{erfc}(a/\sqrt2)/2}.
//' 2. For large `a` integrate the upper tail by parts using
//'    \eqn{x\phi(x)=-\phi'(x)}. For \eqn{I_k=\int_a^\infty x^{-k}\phi(x)\,dx},
//'    \eqn{I_k=\phi(a)a^{-k-1}-(k+1)I_{k+2}}. Three substitutions give
//' \deqn{I_0=\frac{\phi(a)}a(1-a^{-2}+3a^{-4})-15I_6.}
//' 3. From 25 onward omit the remainder and take the log using `inv_a2`
//'    and `log1p`, with \eqn{\log\phi(a)=-(a^2+\log(2\pi))/2}.
//'
//' @section What must not change:
//' The tail series is asymptotic. Do not treat it as an exact identity.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-phase-ab-regressions.R`
//' @noRd
inline double log_norm_tail_neg(double z_neg) {
  const double a = -z_neg;
  if (a < 25.0) {
    const double p = 0.5 * std::erfc(a * kInvSqrt2);
    if (p > 0.0) return std::log(p);
  }
  const double inv_a2 = 1.0 / (a * a);
  return -0.5 * a * a - std::log(a) - 0.5 * kLog2Pi +
         std::log1p(-inv_a2 * (1.0 - 3.0 * inv_a2));
}

// Accurate log(Phi(hi) - Phi(lo)) for lo < hi.
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' A normal log interval probability
//'
//' Supplies Gaussian bin masses to the quantile and z integrators.
//'
//' @section Model and estimand of a normal log interval probability:
//' For standard normal \eqn{Z} return \eqn{\log P(l<Z\le h)}.
//' Empty intervals have log mass \eqn{-\infty}.
//'
//' @section Derivation:
//' 1. In a left tail use \eqn{a=\log\Phi(h)}, \eqn{b=\log\Phi(l)} from
//'    `log_norm_tail_neg()`. Reflect positive intervals about zero first.
//'    `log_phi_interval_cpp()` uses the same subtraction with R log tails.
//' \deqn{\log(e^a-e^b)=a+\log[-\operatorname{expm1}(b-a)].}
//' 2. Across zero subtract the two exterior tails from one. The probability
//'    helpers `norm_interval_prob_exact()` and `norm_interval_prob_fast()` work
//'    before logging. The fast version drops intervals beyond ten SDs and
//'    treats the full central ten SDs on either side as mass one.
//' 3. For log masses \eqn{v_i}, `vec_lse()` computes
//'    \eqn{m+\log\sum_i\exp(v_i-m)} with \eqn{m=\max_i v_i}.
//'
//' @section What must not change:
//' Retain repeated terms when comparing mixture tails. Unconditional tiny
//' mass can be material after selection.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-phase-ab-regressions.R`
//' * `tests/testthat/test-maths-native-selection.R`
//' @noRd
inline double log_norm_interval(double lo, double hi) {
  if (!(hi > lo)) return -std::numeric_limits<double>::infinity();
  if (lo >= 0.0) {
    const double a = log_norm_tail_neg(-lo);
    const double b = std::isfinite(hi) ? log_norm_tail_neg(-hi) : -std::numeric_limits<double>::infinity();
    if (!std::isfinite(b)) return a;
    const double d = b - a;
    if (d >= 0.0) return -std::numeric_limits<double>::infinity();
    return a + std::log(-std::expm1(d));
  }
  if (hi <= 0.0) {
    const double a = log_norm_tail_neg(hi);
    const double b = std::isfinite(lo) ? log_norm_tail_neg(lo) : -std::numeric_limits<double>::infinity();
    if (!std::isfinite(b)) return a;
    const double d = b - a;
    if (d >= 0.0) return -std::numeric_limits<double>::infinity();
    return a + std::log(-std::expm1(d));
  }
  const double pl = std::isfinite(lo) ? 0.5 * std::erfc(-lo * kInvSqrt2) : 0.0;
  const double pu = std::isfinite(hi) ? 0.5 * std::erfc(hi * kInvSqrt2) : 0.0;
  const double p = 1.0 - pl - pu;
  return (p > 0.0) ? std::log(p) : -std::numeric_limits<double>::infinity();
}

// Compute log(sum(exp(vals))) cleanly.
// See `log_norm_interval()` for the model and derivation.
inline double vec_lse(const std::vector<double>& vals) {
  double mx = -std::numeric_limits<double>::infinity();
  for (double v : vals) if (v > mx) mx = v;
  if (!std::isfinite(mx)) return -std::numeric_limits<double>::infinity();
  double s = 0.0;
  for (double v : vals) s += std::exp(v - mx);
  return mx + std::log(s);
}

inline SEXP make_err_list(const char* code, int draw_1based, double value) {
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
  SEXP nms = PROTECT(Rf_allocVector(STRSXP, 3));
  SET_STRING_ELT(nms, 0, Rf_mkChar("error"));
  SET_STRING_ELT(nms, 1, Rf_mkChar("draw"));
  SET_STRING_ELT(nms, 2, Rf_mkChar("value"));
  Rf_setAttrib(out, R_NamesSymbol, nms);
  SET_VECTOR_ELT(out, 0, Rf_mkString(code));
  SET_VECTOR_ELT(out, 1, Rf_ScalarInteger(draw_1based));
  SET_VECTOR_ELT(out, 2, Rf_ScalarReal(value));
  UNPROTECT(2);
  return out;
}

struct MvInputs {
  int n = 0;
  int N = 0;
  int J = 0;
  bool tau_is_list = false;
  const double* V = nullptr;
  const double* weights = nullptr;
  const double* tau_mat = nullptr;
  std::vector<const double*> tau_list;
  std::vector<int> owner;
  std::vector<const double*> kernels;
};

MvInputs parse_mv_inputs(int n, int N, SEXP V_s, SEXP kernels_s, SEXP weights_s,
                         SEXP tau_s, SEXP owner_s) {
  MvInputs mv;
  mv.n = n;
  mv.N = N;
  if (TYPEOF(V_s) != REALSXP || !Rf_isMatrix(V_s) || Rf_nrows(V_s) != N || Rf_ncols(V_s) != N) {
    Rf_error("Invalid V matrix in mv kernel.");
  }
  mv.V = REAL(V_s);
  if (TYPEOF(kernels_s) != VECSXP) Rf_error("Invalid kernels list in mv kernel.");
  mv.J = Rf_length(kernels_s);
  mv.kernels.resize(mv.J);
  for (int j = 0; j < mv.J; ++j) {
    SEXP kj = VECTOR_ELT(kernels_s, j);
    if (TYPEOF(kj) != REALSXP || !Rf_isMatrix(kj) || Rf_nrows(kj) != N || Rf_ncols(kj) != N) {
      Rf_error("Invalid kernel matrix dimensions in mv kernel.");
    }
    mv.kernels[j] = REAL(kj);
  }
  if (mv.J > 0) {
    if (TYPEOF(weights_s) != REALSXP || !Rf_isMatrix(weights_s) ||
        Rf_nrows(weights_s) != n || Rf_ncols(weights_s) != mv.J) {
      Rf_error("Invalid weights matrix in mv kernel.");
    }
    mv.weights = REAL(weights_s);
    if (TYPEOF(tau_s) == VECSXP) {
      mv.tau_is_list = true;
      int m = Rf_length(tau_s);
      mv.tau_list.resize(m);
      for (int t = 0; t < m; ++t) {
        SEXP tt = VECTOR_ELT(tau_s, t);
        if (TYPEOF(tt) != REALSXP || !Rf_isMatrix(tt) || Rf_nrows(tt) != n || Rf_ncols(tt) != N) {
          Rf_error("Invalid tau list element in mv kernel.");
        }
        mv.tau_list[t] = REAL(tt);
      }
      if (TYPEOF(owner_s) != INTSXP || Rf_length(owner_s) != mv.J) {
        Rf_error("Invalid owner index vector in mv kernel.");
      }
      const int* ow = INTEGER(owner_s);
      mv.owner.resize(mv.J);
      for (int j = 0; j < mv.J; ++j) {
        if (ow[j] < 1 || ow[j] > m) Rf_error("Owner index out of bounds in mv kernel.");
        mv.owner[j] = ow[j] - 1;
      }
    } else if (TYPEOF(tau_s) == REALSXP && Rf_isMatrix(tau_s) &&
               Rf_nrows(tau_s) == n && Rf_ncols(tau_s) == N) {
      mv.tau_is_list = false;
      mv.tau_mat = REAL(tau_s);
    } else {
      Rf_error("Invalid tau argument in mv kernel.");
    }
  }
  return mv;
}

struct BlockSlice {
  int k = 0;
  std::vector<int> rows;  // 0-based indices into 0..N-1
  std::vector<double> Vb; // k*k row-major
  std::vector<double> Kb; // J*k*k row-major per kernel
};

std::vector<BlockSlice> slice_blocks(const MvInputs& mv, SEXP part_s) {
  if (TYPEOF(part_s) != VECSXP) Rf_error("Invalid partition list in mv kernel.");
  const int B = Rf_length(part_s);
  std::vector<BlockSlice> blocks(B);
  for (int b = 0; b < B; ++b) {
    SEXP rb = VECTOR_ELT(part_s, b);
    if (TYPEOF(rb) != INTSXP) Rf_error("Invalid partition block indices.");
    const int k = Rf_length(rb);
    if (k < 1) Rf_error("Empty partition block.");
    const int* rp = INTEGER(rb);
    BlockSlice& sl = blocks[b];
    sl.k = k;
    sl.rows.resize(k);
    for (int r = 0; r < k; ++r) {
      if (rp[r] < 1 || rp[r] > mv.N) Rf_error("Partition row index out of bounds.");
      sl.rows[r] = rp[r] - 1;
    }
    sl.Vb.resize(static_cast<std::size_t>(k) * k);
    for (int r = 0; r < k; ++r) {
      const int gr = sl.rows[r];
      for (int c = 0; c < k; ++c) {
        const int gc = sl.rows[c];
        sl.Vb[r * k + c] = mv.V[gr + static_cast<std::size_t>(gc) * mv.N];
      }
    }
    sl.Kb.resize(static_cast<std::size_t>(mv.J) * k * k);
    for (int j = 0; j < mv.J; ++j) {
      const double* kj = mv.kernels[j];
      double* dst = sl.Kb.data() + static_cast<std::size_t>(j) * k * k;
      for (int r = 0; r < k; ++r) {
        const int gr = sl.rows[r];
        for (int c = 0; c < k; ++c) {
          const int gc = sl.rows[c];
          dst[r * k + c] = kj[gr + static_cast<std::size_t>(gc) * mv.N];
        }
      }
    }
  }
  return blocks;
}

// Assemble full symmetric k x k covariance M (row-major) for draw i.
// If add_sampling is false, omits Vb (returns G only).
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The post-fit block covariance
//'
//' Combines the kernel coefficients and row scales for one set of outcomes.
//'
//' @section Model and estimand of the post-fit block covariance:
//' For one draw let \eqn{G} be the covariance of the random effects in
//' the block and \eqn{V} the fixed contribution `Vb`. Return \eqn{G} alone
//' or \eqn{M=V+G} including sampling noise independent of the effects.
//' The caller supplies both terms for its target. For weighted leverage
//' and GVIF, `.marginal_inputs()` divides sampling and within-cluster variances
//' by the case power and leaves shared cluster covariance unchanged.
//'
//' @section Derivation:
//' 1. A covariance basis `Kb` has coefficient \eqn{w_j} from `weights`.
//'    Multiplying a random effect by row SDs scales both covariance axes.
//'    With owner \eqn{o(j)} this gives
//' \deqn{G_{rc}=\sum_j w_j\tau_{o(j),r}\tau_{o(j),c}K_{j,rc}.}
//' 2. For shared `tau_mat`, sum kernels first. For separate scales read
//'    `tau_buf` for each owner. Mirror each lower entry, adding `Vb` once
//'    when `add_sampling` is set.
//'
//' @section What must not change:
//' Keep both axes in `sl.rows` order. Coefficients may be signed. An empty
//' kernel list means zero random covariance.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-maths-native-selection.R`
//' * `tests/testthat/test-phase-ab-regressions.R`
//' @noRd
inline void assemble_block_cov(const MvInputs& mv, const BlockSlice& sl, int i,
                               bool add_sampling, double* M, double* tau_buf) {
  const int k = sl.k;
  const int J = mv.J;
  const int n = mv.n;
  if (add_sampling) {
    std::copy(sl.Vb.begin(), sl.Vb.end(), M);
  } else {
    std::fill(M, M + static_cast<std::size_t>(k) * k, 0.0);
  }
  if (J == 0) return;

  if (!mv.tau_is_list) {
    for (int r = 0; r < k; ++r) {
      tau_buf[r] = mv.tau_mat[i + static_cast<std::size_t>(sl.rows[r]) * n];
    }
    for (int r = 0; r < k; ++r) {
      const double tr = tau_buf[r];
      for (int c = 0; c <= r; ++c) {
        double s = 0.0;
        const std::size_t off = static_cast<std::size_t>(r) * k + c;
        for (int j = 0; j < J; ++j) {
          const double w = mv.weights[i + static_cast<std::size_t>(j) * n];
          s += w * sl.Kb[static_cast<std::size_t>(j) * k * k + off];
        }
        const double inc = (tr * tau_buf[c]) * s;
        M[r * k + c] += inc;
        if (c != r) M[c * k + r] += inc;
      }
    }
  } else {
    for (int j = 0; j < J; ++j) {
      const double w = mv.weights[i + static_cast<std::size_t>(j) * n];
      if (w == 0.0) continue;
      const double* tmat = mv.tau_list[mv.owner[j]];
      for (int r = 0; r < k; ++r) {
        tau_buf[r] = tmat[i + static_cast<std::size_t>(sl.rows[r]) * n];
      }
      const double* K = sl.Kb.data() + static_cast<std::size_t>(j) * k * k;
      for (int r = 0; r < k; ++r) {
        const double wtr = w * tau_buf[r];
        for (int c = 0; c <= r; ++c) {
          const double inc = (wtr * tau_buf[c]) * K[r * k + c];
          M[r * k + c] += inc;
          if (c != r) M[c * k + r] += inc;
        }
      }
    }
  }
}

// Lower-triangular Cholesky L (row-major, L * L^T = M). Returns false if non-PD.
// See `rm_mv_terms()` for the model and derivation.
inline bool chol_lower(const double* M, double* L, int k) {
  for (int r = 0; r < k; ++r) {
    for (int c = 0; c <= r; ++c) {
      double s = M[r * k + c];
      for (int t = 0; t < c; ++t) s -= L[r * k + t] * L[c * k + t];
      if (r == c) {
        if (!std::isfinite(s) || s <= 0.0) return false;
        L[r * k + r] = std::sqrt(s);
      } else {
        L[r * k + c] = s / L[c * k + c];
      }
    }
    for (int c = r + 1; c < k; ++c) L[r * k + c] = 0.0;
  }
  return true;
}

// Invert lower-triangular L into Linv (lower-triangular, row-major).
// See `block_rcond1()` for the model and derivation.
inline void invert_lower(const double* L, double* Linv, int k) {
  for (int r = 0; r < k; ++r) {
    const double inv_diag = 1.0 / L[r * k + r];
    Linv[r * k + r] = inv_diag;
    for (int c = 0; c < r; ++c) {
      double s = 0.0;
      for (int t = c; t < r; ++t) s -= L[r * k + t] * Linv[t * k + c];
      Linv[r * k + c] = s * inv_diag;
    }
    for (int c = r + 1; c < k; ++c) Linv[r * k + c] = 0.0;
  }
}

// Compute Q = Linv^T * Linv (symmetric, row-major).
// See `block_rcond1()` for the model and derivation.
inline void precision_from_linv(const double* Linv, double* Q, int k) {
  for (int r = 0; r < k; ++r) {
    for (int c = 0; c <= r; ++c) {
      double s = 0.0;
      for (int t = r; t < k; ++t) s += Linv[t * k + r] * Linv[t * k + c];
      Q[r * k + c] = s;
      Q[c * k + r] = s;
    }
  }
}

// See `block_rcond1()` for the model and derivation.
inline double mat_norm1(const double* A, int k) {
  double best = 0.0;
  for (int c = 0; c < k; ++c) {
    double s = 0.0;
    for (int r = 0; r < k; ++r) s += std::abs(A[r * k + c]);
    if (s > best) best = s;
  }
  return best;
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The precision availability diagnostic
//'
//' Checks whether a covariance block supports the requested precision calculation.
//'
//' @section Model and estimand of the precision availability diagnostic:
//' For positive definite block covariance \eqn{M}, estimate the reciprocal
//' condition number \eqn{1/(\|M\|_1\|M^{-1}\|_1)} before using its precision.
//'
//' @section Derivation:
//' 1. `mat_norm1` takes the largest absolute column sum. For one row return
//'    one. For two, the adjugate has the same norm as `M`, giving
//'    \eqn{\det(M)/\|M\|_1^2}.
//' 2. Otherwise `chol_lower()` supplies \eqn{LL^\top=M}. `invert_lower()`
//'    solves \eqn{LB=I} columnwise and `precision_from_linv()` forms
//'    \eqn{Q=B^\top B}. Return the reciprocal product of `nm` and `nq`.
//'
//' @section What must not change:
//' A precision refusal is specific to the requesting calculation. It need
//' not invalidate a joint density.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-mv-fastpaths.R`
//' * `tests/testthat/test-influence.R`
//' @noRd
inline double block_rcond1(const double* M, const double* L, double* Linv, double* Q, int k) {
  if (k == 1) {
    return (std::isfinite(M[0]) && M[0] > 0.0) ? 1.0 : 0.0;
  }
  const double nm = mat_norm1(M, k);
  if (!std::isfinite(nm) || nm <= 0.0) return 0.0;
  if (k == 2) {
    const double det = L[0] * L[0] * L[3] * L[3];
    if (!std::isfinite(det) || det <= 0.0) return 0.0;
    return det / (nm * nm);
  }
  invert_lower(L, Linv, k);
  precision_from_linv(Linv, Q, k);
  const double nq = mat_norm1(Q, k);
  if (!std::isfinite(nq) || nq <= 0.0) return 0.0;
  return 1.0 / (nm * nq);
}

// See `log_norm_interval()` for the model and derivation.
inline double log_phi_interval_cpp(double lo, double hi) {
  if (lo > 0.0) {
    const double lp_lo = Rf_pnorm5(-lo, 0.0, 1.0, 1, 1);
    const double lp_hi = Rf_pnorm5(-hi, 0.0, 1.0, 1, 1);
    const double diff = lp_hi - lp_lo;
    if (!(diff < 0.0)) return R_NegInf;
    return lp_lo + std::log(-std::expm1(diff));
  }
  const double lp_hi = Rf_pnorm5(hi, 0.0, 1.0, 1, 1);
  const double lp_lo = Rf_pnorm5(lo, 0.0, 1.0, 1, 1);
  const double diff = lp_lo - lp_hi;
  if (!(diff < 0.0)) return R_NegInf;
  return lp_hi + std::log(-std::expm1(diff));
}

} // namespace

// ---------------------------------------------------------------------------
// 1. rm_mv_terms: multivariate Gaussian joint loglik or conditional moments
// ---------------------------------------------------------------------------
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The joint Gaussian score and deletion moments
//'
//' Evaluates a complete observation vector or conditions each row on the rest.
//'
//' @section Model and estimand of the joint Gaussian score and deletion moments:
//' For one draw, independent blocks have \eqn{Y\sim N(m,M)} with `loc`
//' including any bias shift and `M` from `assemble_block_cov()`.
//' `.mv_terms()` requests either the full joint log density or the mean
//' and variance of each \eqn{Y_i\mid Y_{-i}}. `.selection_conditional()`
//' requests the latter for its Gaussian law before publication weighting.
//'
//' @section Derivation:
//' 1. Factor \eqn{M=LL^\top} by `chol_lower()` using the recurrence in
//'    `BlockCovChol::evaluate()`. Forward substitution on
//'    `res` \eqn{r=y-m} gives \eqn{u=L^{-1}r}. The derivative of this map
//'    has absolute determinant \eqn{1/\prod_j L_{jj}}. Add to `out_lj`
//'    for each block of size \eqn{k}
//' \deqn{-\tfrac12(k\log(2\pi)+u^\top u)-\sum_j\log L_{jj}.}
//' 2. For deletion form \eqn{Q=L^{-\top}L^{-1}}. Replacing \eqn{y_i} by
//'    \eqn{y_i+h} changes the quadratic by \eqn{2h(Qr)_i+h^2 Q_{ii}}.
//'    Completing the square gives `out_var` \eqn{=1/Q_{ii}} and
//'    `out_mean` \eqn{=y_i-(Qr)_i/Q_{ii}}.
//' 3. For two rows the code expands the triangular solves. For one row
//'    nothing remains to condition on. Integer mode two also checks the
//'    reciprocal condition number.
//'
//' @section What must not change:
//' Do not sum row deletion densities to get the joint score. Keep the
//' original indices when returning conditional moments.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-maths-native-selection.R`
//' * `tests/testthat/test-maths-likelihood.R`
//' * `maths/checks/native-gaussian.wl`
//' @noRd
extern "C" SEXP rm_mv_terms(SEXP y_s, SEXP loc_s, SEXP V_s, SEXP kernels_s,
                            SEXP weights_s, SEXP tau_s, SEXP owner_s,
                            SEXP part_s, SEXP joint_s) {
  if (TYPEOF(y_s) != REALSXP || TYPEOF(loc_s) != REALSXP || !Rf_isMatrix(loc_s) ||
      Rf_length(joint_s) != 1 ||
      (TYPEOF(joint_s) != LGLSXP && TYPEOF(joint_s) != INTSXP)) {
    Rf_error("Invalid arguments to rm_mv_terms.");
  }
  const int n = Rf_nrows(loc_s);
  const int N = Rf_ncols(loc_s);
  if (Rf_length(y_s) != N) Rf_error("Length of y does not match location columns.");
  bool joint = false;
  bool check_rcond = false;
  if (TYPEOF(joint_s) == LGLSXP) {
    if (LOGICAL(joint_s)[0] == NA_LOGICAL) Rf_error("Invalid arguments to rm_mv_terms.");
    joint = LOGICAL(joint_s)[0] != 0;
  } else {
    const int mode = INTEGER(joint_s)[0];
    if (mode == NA_INTEGER) Rf_error("Invalid arguments to rm_mv_terms.");
    joint = (mode == 1);
    check_rcond = (mode == 2);
  }
  const double* y = REAL(y_s);
  const double* loc = REAL(loc_s);

  const MvInputs mv = parse_mv_inputs(n, N, V_s, kernels_s, weights_s, tau_s, owner_s);
  const std::vector<BlockSlice> blocks = slice_blocks(mv, part_s);

  SEXP ans_joint = R_NilValue, ans_mean = R_NilValue, ans_var = R_NilValue;
  double* out_lj = nullptr;
  double* out_mean = nullptr;
  double* out_var = nullptr;
  if (joint) {
    ans_joint = PROTECT(Rf_allocVector(REALSXP, n));
    out_lj = REAL(ans_joint);
    std::fill(out_lj, out_lj + n, 0.0);
  } else {
    ans_mean = PROTECT(Rf_allocMatrix(REALSXP, n, N));
    ans_var = PROTECT(Rf_allocMatrix(REALSXP, n, N));
    out_mean = REAL(ans_mean);
    out_var = REAL(ans_var);
    std::fill(out_mean, out_mean + static_cast<std::size_t>(n) * N, 0.0);
    std::fill(out_var, out_var + static_cast<std::size_t>(n) * N, 0.0);
  }

  int max_k = 1;
  for (const auto& sl : blocks) max_k = std::max(max_k, sl.k);
  std::vector<double> M(static_cast<std::size_t>(max_k) * max_k);
  std::vector<double> L(static_cast<std::size_t>(max_k) * max_k);
  std::vector<double> Linv(static_cast<std::size_t>(max_k) * max_k);
  std::vector<double> Q(static_cast<std::size_t>(max_k) * max_k);
  std::vector<double> tau_buf(max_k);
  std::vector<double> res(max_k);
  std::vector<double> u(max_k);

  for (const auto& sl : blocks) {
    const int k = sl.k;
    for (int i = 0; i < n; ++i) {
      if ((i & 1023) == 0) R_CheckUserInterrupt();
      assemble_block_cov(mv, sl, i, true, M.data(), tau_buf.data());
      for (int r = 0; r < k; ++r) {
        const int gr = sl.rows[r];
        res[r] = y[gr] - loc[i + static_cast<std::size_t>(gr) * n];
      }
      if (k == 1) {
        const double v = M[0];
        if (!std::isfinite(v) || v <= 0.0) {
          UNPROTECT(joint ? 1 : 2);
          return make_err_list(check_rcond ? "precision" : "singular", i + 1, 0.0);
        }
        if (joint) {
          out_lj[i] += -0.5 * (kLog2Pi + std::log(v) + (res[0] * res[0]) / v);
        } else {
          const int gr = sl.rows[0];
          out_var[i + static_cast<std::size_t>(gr) * n] = v;
          out_mean[i + static_cast<std::size_t>(gr) * n] = loc[i + static_cast<std::size_t>(gr) * n];
        }
      } else if (k == 2) {
        const double v00 = M[0], v10 = M[2], v11 = M[3];
        if (!std::isfinite(v00) || v00 <= 0.0) {
          UNPROTECT(joint ? 1 : 2);
          return make_err_list(check_rcond ? "precision" : "singular", i + 1, 0.0);
        }
        const double l00 = std::sqrt(v00);
        const double l10 = v10 / l00;
        const double d11 = v11 - l10 * l10;
        if (!std::isfinite(d11) || d11 <= 0.0) {
          UNPROTECT(joint ? 1 : 2);
          return make_err_list(check_rcond ? "precision" : "singular", i + 1, 0.0);
        }
        const double l11 = std::sqrt(d11);
        if (check_rcond) {
          const double nm = std::max(std::abs(v00), std::abs(v11)) + std::abs(v10);
          const double rc = (v00 * d11) / (nm * nm);
          if (!std::isfinite(rc) || rc <= 2e-10) {
            UNPROTECT(joint ? 1 : 2);
            return make_err_list("precision", i + 1, rc);
          }
        }
        if (joint) {
          const double u0 = res[0] / l00;
          const double u1 = (res[1] - l10 * u0) / l11;
          out_lj[i] += -0.5 * (2.0 * kLog2Pi + u0 * u0 + u1 * u1) - std::log(l00) - std::log(l11);
        } else {
          const double inv00 = 1.0 / l00;
          const double inv11 = 1.0 / l11;
          const double inv10 = -l10 * inv00 * inv11;
          const double q00 = inv00 * inv00 + inv10 * inv10;
          const double q10 = inv10 * inv11;
          const double q11 = inv11 * inv11;
          const double var0 = 1.0 / q00;
          const double var1 = 1.0 / q11;
          const int g0 = sl.rows[0], g1 = sl.rows[1];
          out_var[i + static_cast<std::size_t>(g0) * n] = var0;
          out_var[i + static_cast<std::size_t>(g1) * n] = var1;
          out_mean[i + static_cast<std::size_t>(g0) * n] = y[g0] - (q00 * res[0] + q10 * res[1]) * var0;
          out_mean[i + static_cast<std::size_t>(g1) * n] = y[g1] - (q10 * res[0] + q11 * res[1]) * var1;
        }
      } else {
        if (!chol_lower(M.data(), L.data(), k)) {
          UNPROTECT(joint ? 1 : 2);
          return make_err_list(check_rcond ? "precision" : "singular", i + 1, 0.0);
        }
        if (joint) {
          double quad = 0.0;
          double logdet_half = 0.0;
          for (int r = 0; r < k; ++r) {
            double s = res[r];
            for (int c = 0; c < r; ++c) s -= L[r * k + c] * u[c];
            const double lrr = L[r * k + r];
            u[r] = s / lrr;
            quad += u[r] * u[r];
            logdet_half += std::log(lrr);
          }
          out_lj[i] += -0.5 * (k * kLog2Pi + quad) - logdet_half;
        } else {
          invert_lower(L.data(), Linv.data(), k);
          precision_from_linv(Linv.data(), Q.data(), k);
          if (check_rcond) {
            const double nm = mat_norm1(M.data(), k);
            const double nq = mat_norm1(Q.data(), k);
            const double rc = (nm > 0.0 && nq > 0.0) ? (1.0 / (nm * nq)) : 0.0;
            if (!std::isfinite(rc) || rc <= 2e-10) {
              UNPROTECT(2);
              return make_err_list("precision", i + 1, rc);
            }
          }
          for (int r = 0; r < k; ++r) {
            const int gr = sl.rows[r];
            const double vr = 1.0 / Q[r * k + r];
            double qres = 0.0;
            for (int c = 0; c < k; ++c) qres += Q[r * k + c] * res[c];
            out_var[i + static_cast<std::size_t>(gr) * n] = vr;
            out_mean[i + static_cast<std::size_t>(gr) * n] = y[gr] - qres * vr;
          }
        }
      }
    }
  }

  if (joint) {
    UNPROTECT(1);
    return ans_joint;
  }
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SEXP nms = PROTECT(Rf_allocVector(STRSXP, 2));
  SET_STRING_ELT(nms, 0, Rf_mkChar("mean"));
  SET_STRING_ELT(nms, 1, Rf_mkChar("variance"));
  Rf_setAttrib(out, R_NamesSymbol, nms);
  SET_VECTOR_ELT(out, 0, ans_mean);
  SET_VECTOR_ELT(out, 1, ans_var);
  UNPROTECT(4);
  return out;
}

// ---------------------------------------------------------------------------
// 2. rm_mv_gls_geometry: exact block-diagonal GLS leverage and residuals
// ---------------------------------------------------------------------------
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The GLS leverage and residual sums
//'
//' Accumulates draw-specific diagnostics for `.gls_geometry()`.
//'
//' @section Model and estimand of the GLS leverage and residual sums:
//' At each requested draw let \eqn{M=LL^\top} be the covariance used for fitting
//' and \eqn{X} the member design basis. For \eqn{Y\sim N(X\beta,M)}
//' return sums of the diagonal of the GLS hat matrix \eqn{H}. When requested
//' also sum residuals, their SDs and their standardized values. Marginal
//' residuals are \eqn{(I-H)y}. Estimate residuals are fitted sampling errors
//' \eqn{VM^{-1}(I-H)y} for sampling covariance \eqn{V}.
//'
//' @section Derivation:
//' 1. Whiten `basis` by block and factor \eqn{Z=L^{-1}X=Q_z R} by thin QR.
//'    Least squares projects the whitened outcome onto `Qz`. Back on the
//'    outcome scale this gives
//' \deqn{H=LQ_zQ_z^\top L^{-1}=UW^\top,\qquad U=LQ_z,\quad W=L^{-\top}Q_z.}
//' 2. Each leverage is the dot product of corresponding rows of `U` and `W`.
//'    Form `resid` \eqn{=y-U(W^\top y)}. Gaussian regression of sampling
//'    noise on the total residual multiplies this by \eqn{VM^{-1}} for
//'    `resid_est`.
//' 3. In whitened coordinates the residual covariance is \eqn{I-Q_zQ_z^\top}.
//'    Map it back by \eqn{A=L} or \eqn{A=VL^{-\top}} (`Av` transposed).
//'    For row \eqn{a_i} of \eqn{A}, `projected` computes
//' \deqn{v_i=\|a_i\|^2-\|a_iQ_z\|^2=\|a_i-a_iQ_zQ_z^\top\|^2.}
//' 4. Use the last form near cancellation. If a covariance row touches only
//'    indicators in the design, its residual and SD vanish identically.
//'    Otherwise accumulate \eqn{r_i,\sqrt{v_i},r_i/\sqrt{v_i}} in `totals`.
//'
//' @section What must not change:
//' Leave a structurally zero residual's standardized value undefined.
//' With case powers, `.gls_geometry()` uses the fitting projection but computes
//' residual variances in R using the original observation covariance.
//' Average after standardization.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-influence.R`
//' * `tests/testthat/test-phase-ab-regressions.R`
//' @noRd
extern "C" SEXP rm_mv_gls_geometry(SEXP y_s, SEXP V_s, SEXP kernels_s, SEXP weights_s,
                                   SEXP tau_s, SEXP owner_s, SEXP part_s, SEXP basis_s,
                                   SEXP row_idx_s, SEXP do_res_s, SEXP depth_est_s,
                                   SEXP rows_exact_s) {
  if (TYPEOF(y_s) != REALSXP || TYPEOF(basis_s) != REALSXP || !Rf_isMatrix(basis_s) ||
      TYPEOF(row_idx_s) != INTSXP || TYPEOF(do_res_s) != LGLSXP || Rf_length(do_res_s) != 1 ||
      TYPEOF(depth_est_s) != LGLSXP || Rf_length(depth_est_s) != 1) {
    Rf_error("Invalid arguments to rm_mv_gls_geometry.");
  }
  const int N = Rf_length(y_s);
  const int p = Rf_ncols(basis_s);
  if (Rf_nrows(basis_s) != N || p < 1) Rf_error("Invalid basis matrix in rm_mv_gls_geometry.");
  const int n_total = Rf_nrows(weights_s);
  const bool do_res = LOGICAL(do_res_s)[0] != 0;
  const bool depth_est = LOGICAL(depth_est_s)[0] != 0;
  const int* r_exact = nullptr;
  if (do_res) {
    if (TYPEOF(rows_exact_s) != LGLSXP || Rf_length(rows_exact_s) != N) {
      Rf_error("Invalid rows_exact in rm_mv_gls_geometry.");
    }
    r_exact = LOGICAL(rows_exact_s);
  }

  const MvInputs mv = parse_mv_inputs(n_total, N, V_s, kernels_s, weights_s, tau_s, owner_s);
  const std::vector<BlockSlice> blocks = slice_blocks(mv, part_s);
  const double* y = REAL(y_s);
  const double* basis = REAL(basis_s); // column-major N x p
  const int n_idx = Rf_length(row_idx_s);
  const int* idx_ptr = INTEGER(row_idx_s);

  SEXP totals_s = PROTECT(Rf_allocMatrix(REALSXP, N, 4));
  double* totals = REAL(totals_s);
  std::fill(totals, totals + static_cast<std::size_t>(N) * 4, 0.0);

  int max_k = 1;
  for (const auto& sl : blocks) max_k = std::max(max_k, sl.k);
  const int B = static_cast<int>(blocks.size());

  // Per-block Cholesky factors stored across blocks for a single draw.
  std::vector<std::vector<double>> L_blocks(B);
  for (int b = 0; b < B; ++b) {
    L_blocks[b].resize(static_cast<std::size_t>(blocks[b].k) * blocks[b].k);
  }
  std::vector<double> M(static_cast<std::size_t>(max_k) * max_k);
  std::vector<double> Linv(static_cast<std::size_t>(max_k) * max_k);
  std::vector<double> Qtmp(static_cast<std::size_t>(max_k) * max_k);
  std::vector<double> tau_buf(max_k);
  std::vector<double> diag_M(N);
  std::vector<unsigned char> zero_res(N);

  // Column-major N x p matrices Z -> Qz, U = L Qz, W = L^{-T} Qz
  std::vector<double> Z(static_cast<std::size_t>(N) * p);
  std::vector<double> Qz(static_cast<std::size_t>(N) * p);
  std::vector<double> U(static_cast<std::size_t>(N) * p);
  std::vector<double> W(static_cast<std::size_t>(N) * p);
  std::vector<double> hh_beta(p);
  std::vector<double> R_diag(p);
  std::vector<double> wy(p);
  std::vector<double> resid(N);
  std::vector<double> resid_est(N);
  std::vector<double> v_vec(N);
  std::vector<double> tmp_b(max_k);
  std::vector<double> tmp_b2(max_k);
  std::vector<double> Av(static_cast<std::size_t>(max_k) * max_k);
  std::vector<double> coef(p), gap(N);

  // P (y - X beta) is zero in every row whose indicator is in the design. A
  // residual weights these values by a row of a covariance, so it is zero when
  // that row touches no other rows.
  auto only_exact = [&](const BlockSlice& sl, const double* row) {
    for (int c = 0; c < sl.k; ++c) if (row[c] != 0.0 && !r_exact[sl.rows[c]]) return 0;
    return 1;
  };

  // |a|^2 - |Q^T a|^2 for a row a of the block. When the two nearly cancel, as
  // for a factor level observed once, sum the squares of a - Q Q^T a instead.
  auto projected = [&](const BlockSlice& sl, const double* a, int stride, int size, double full) {
    double value = full;
    for (int col = 0; col < p; ++col) value -= coef[col] * coef[col];
    if (value > 1e-6 * full) return value;
    std::fill(gap.begin(), gap.end(), 0.0);
    for (int c = 0; c < size; ++c) gap[sl.rows[c]] = a[c * stride];
    for (int col = 0; col < p; ++col) {
      const double* qcol = Qz.data() + static_cast<std::size_t>(col) * N;
      for (int r = 0; r < N; ++r) gap[r] -= coef[col] * qcol[r];
    }
    value = 0.0;
    for (double g : gap) value += g * g;
    return value;
  };

  for (int ii = 0; ii < n_idx; ++ii) {
    if ((ii & 255) == 0) R_CheckUserInterrupt();
    const int i = idx_ptr[ii] - 1;
    if (i < 0 || i >= n_total) {
      UNPROTECT(1);
      Rf_error("Draw index out of bounds in rm_mv_gls_geometry.");
    }

    // 1. Assemble & factor each block, check rcond, solve L_b Z_b = basis_b.
    for (int b = 0; b < B; ++b) {
      const auto& sl = blocks[b];
      const int k = sl.k;
      double* Lb = L_blocks[b].data();
      assemble_block_cov(mv, sl, i, true, M.data(), tau_buf.data());
      if (!chol_lower(M.data(), Lb, k)) {
        UNPROTECT(1);
        return make_err_list("precision", i + 1, 0.0);
      }
      const double rc = block_rcond1(M.data(), Lb, Linv.data(), Qtmp.data(), k);
      if (!std::isfinite(rc) || rc <= 2e-10) {
        UNPROTECT(1);
        return make_err_list("precision", i + 1, rc);
      }
      for (int r = 0; r < k; ++r) {
        const int gr = sl.rows[r];
        diag_M[gr] = M[r * k + r];
        if (do_res) zero_res[gr] = only_exact(sl, M.data() + r * k);
      }
      // Forward solve L_b * Z[rows, col] = basis[rows, col]
      for (int col = 0; col < p; ++col) {
        const double* xcol = basis + static_cast<std::size_t>(col) * N;
        double* zcol = Z.data() + static_cast<std::size_t>(col) * N;
        for (int r = 0; r < k; ++r) {
          double s = xcol[sl.rows[r]];
          for (int c = 0; c < r; ++c) s -= Lb[r * k + c] * zcol[sl.rows[c]];
          zcol[sl.rows[r]] = s / Lb[r * k + r];
        }
      }
    }

    // 2. Thin Householder QR of Z (N x p), checking rank tolerance 1e-12.
    double max_diag = 0.0;
    for (int col = 0; col < p; ++col) {
      double* zcol = Z.data() + static_cast<std::size_t>(col) * N;
      double norm2 = 0.0;
      for (int r = col; r < N; ++r) norm2 += zcol[r] * zcol[r];
      const double norm = std::sqrt(norm2);
      const double diag_val = (zcol[col] >= 0.0) ? -norm : norm;
      R_diag[col] = std::abs(diag_val);
      if (R_diag[col] > max_diag) max_diag = R_diag[col];
      if (norm == 0.0 || !std::isfinite(norm)) {
        UNPROTECT(1);
        return make_err_list("ill_conditioned", i + 1, 0.0);
      }
      const double v0 = zcol[col] - diag_val;
      zcol[col] = 1.0;
      double vnorm2 = 1.0;
      for (int r = col + 1; r < N; ++r) {
        zcol[r] /= v0;
        vnorm2 += zcol[r] * zcol[r];
      }
      const double beta = 2.0 / vnorm2;
      hh_beta[col] = beta;
      for (int c2 = col + 1; c2 < p; ++c2) {
        double* z2 = Z.data() + static_cast<std::size_t>(c2) * N;
        double dot = z2[col];
        for (int r = col + 1; r < N; ++r) dot += zcol[r] * z2[r];
        const double sc = beta * dot;
        z2[col] -= sc;
        for (int r = col + 1; r < N; ++r) z2[r] -= sc * zcol[r];
      }
    }
    if (!(max_diag > 0.0)) {
      UNPROTECT(1);
      return make_err_list("ill_conditioned", i + 1, 0.0);
    }
    for (int col = 0; col < p; ++col) {
      if (!std::isfinite(R_diag[col]) || R_diag[col] <= 1e-12 * max_diag) {
        UNPROTECT(1);
        return make_err_list("ill_conditioned", i + 1, R_diag[col] / max_diag);
      }
    }

    // Form thin Qz (N x p) by applying Householder reflectors backwards to I_{N x p}.
    std::fill(Qz.begin(), Qz.end(), 0.0);
    for (int col = 0; col < p; ++col) Qz[col + static_cast<std::size_t>(col) * N] = 1.0;
    for (int col = p - 1; col >= 0; --col) {
      const double* v = Z.data() + static_cast<std::size_t>(col) * N;
      const double beta = hh_beta[col];
      for (int c2 = col; c2 < p; ++c2) {
        double* q2 = Qz.data() + static_cast<std::size_t>(c2) * N;
        double dot = q2[col];
        for (int r = col + 1; r < N; ++r) dot += v[r] * q2[r];
        const double sc = beta * dot;
        q2[col] -= sc;
        for (int r = col + 1; r < N; ++r) q2[r] -= sc * v[r];
      }
    }

    // 3. Per block: U_b = L_b Qz_b and W_b = L_b^{-T} Qz_b; leverage = rowSums(U * W).
    for (int b = 0; b < B; ++b) {
      const auto& sl = blocks[b];
      const int k = sl.k;
      const double* Lb = L_blocks[b].data();
      for (int col = 0; col < p; ++col) {
        const double* qcol = Qz.data() + static_cast<std::size_t>(col) * N;
        double* ucol = U.data() + static_cast<std::size_t>(col) * N;
        double* wcol = W.data() + static_cast<std::size_t>(col) * N;
        for (int r = 0; r < k; ++r) {
          double s = 0.0;
          for (int c = 0; c <= r; ++c) s += Lb[r * k + c] * qcol[sl.rows[c]];
          ucol[sl.rows[r]] = s;
        }
        for (int r = k - 1; r >= 0; --r) {
          double s = qcol[sl.rows[r]];
          for (int c = r + 1; c < k; ++c) s -= Lb[c * k + r] * wcol[sl.rows[c]];
          wcol[sl.rows[r]] = s / Lb[r * k + r];
        }
      }
      for (int r = 0; r < k; ++r) {
        const int gr = sl.rows[r];
        double lev = 0.0;
        for (int col = 0; col < p; ++col) {
          lev += U[gr + static_cast<std::size_t>(col) * N] *
                 W[gr + static_cast<std::size_t>(col) * N];
        }
        totals[gr] += lev;
      }
    }

    if (!do_res) continue;

    // 4. Residuals and variance
    for (int col = 0; col < p; ++col) {
      const double* wcol = W.data() + static_cast<std::size_t>(col) * N;
      double s = 0.0;
      for (int r = 0; r < N; ++r) s += wcol[r] * y[r];
      wy[col] = s;
    }
    for (int r = 0; r < N; ++r) {
      double fit_r = 0.0;
      for (int col = 0; col < p; ++col) fit_r += U[r + static_cast<std::size_t>(col) * N] * wy[col];
      resid[r] = y[r] - fit_r;
    }

    if (!depth_est) {
      for (int b = 0; b < B; ++b) {
        const auto& sl = blocks[b];
        for (int r = 0; r < sl.k; ++r) {
          const int gr = sl.rows[r];
          for (int col = 0; col < p; ++col) coef[col] = U[gr + static_cast<std::size_t>(col) * N];
          v_vec[gr] = projected(sl, L_blocks[b].data() + r * sl.k, 1, r + 1, diag_M[gr]);
        }
      }
    } else {
      for (int b = 0; b < B; ++b) {
        const auto& sl = blocks[b];
        const int k = sl.k;
        const double* Lb = L_blocks[b].data();
        // tmp_b = L_b^{-1} resid_b; tmp_b2 = L_b^{-T} tmp_b
        for (int r = 0; r < k; ++r) {
          double s = resid[sl.rows[r]];
          for (int c = 0; c < r; ++c) s -= Lb[r * k + c] * tmp_b[c];
          tmp_b[r] = s / Lb[r * k + r];
        }
        for (int r = k - 1; r >= 0; --r) {
          double s = tmp_b[r];
          for (int c = r + 1; c < k; ++c) s -= Lb[c * k + r] * tmp_b2[c];
          tmp_b2[r] = s / Lb[r * k + r];
        }
        // resid_est_b = V_b * tmp_b2
        for (int r = 0; r < k; ++r) {
          double s = 0.0;
          for (int c = 0; c < k; ++c) s += sl.Vb[r * k + c] * tmp_b2[c];
          resid_est[sl.rows[r]] = s;
        }
        // Av = L_b^{-1} V_b (solve per column c of V_b)
        for (int c = 0; c < k; ++c) {
          for (int r = 0; r < k; ++r) {
            double s = sl.Vb[r * k + c];
            for (int t = 0; t < r; ++t) s -= Lb[r * k + t] * Av[t * k + c];
            Av[r * k + c] = s / Lb[r * k + r];
          }
        }
        // v[r] = colSums(Av^2)[r] - rowSums((V_b * W_b)^2)[r]
        for (int r = 0; r < k; ++r) {
          double term1 = 0.0;
          for (int t = 0; t < k; ++t) term1 += Av[t * k + r] * Av[t * k + r];
          for (int col = 0; col < p; ++col) {
            const double* wcol = W.data() + static_cast<std::size_t>(col) * N;
            coef[col] = 0.0;
            for (int c = 0; c < k; ++c) coef[col] += sl.Vb[r * k + c] * wcol[sl.rows[c]];
          }
          v_vec[sl.rows[r]] = projected(sl, Av.data() + r, k, k, term1);
          zero_res[sl.rows[r]] = only_exact(sl, sl.Vb.data() + r * k);
        }
      }
      resid.swap(resid_est);
    }

    for (int r = 0; r < N; ++r) {
      if (zero_res[r]) {
        totals[r + static_cast<std::size_t>(N) * 3] = NA_REAL;
        continue;
      }
      const double vr = v_vec[r];
      if (!std::isfinite(vr) || vr <= 0.0) {
        UNPROTECT(1);
        return make_err_list("unresolved_var", i + 1, vr);
      }
      const double se_r = std::sqrt(vr);
      totals[r + static_cast<std::size_t>(N) * 1] += resid[r];
      totals[r + static_cast<std::size_t>(N) * 2] += se_r;
      if (!ISNA(totals[r + static_cast<std::size_t>(N) * 3])) {
        totals[r + static_cast<std::size_t>(N) * 3] += resid[r] / se_r;
      }
    }
  }

  UNPROTECT(1);
  return totals_s;
}

// ---------------------------------------------------------------------------
// 3. rm_mv_cond_moments: deterministic BLUP moments for multi-row blocks
// ---------------------------------------------------------------------------
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The conditional latent moments
//'
//' Computes block moments for `.conditional_effect_moments()` and `.reconstruct_selection()`.
//'
//' @section Model and estimand of the conditional latent moments:
//' At one draw the observed deviation `delta` is \eqn{d=u+e}, with
//' independent \eqn{u\sim N(0,G)} and \eqn{e\sim N(0,V)}. Return row means
//' and variances of \eqn{\mathrm{base}+u\mid d} for fitted effects.
//' In selection reconstruction, conditioning on the response and retained
//' sources cancels the publication factors. A case power counts repetitions
//' with their own effects, so \eqn{V} is the original sampling covariance.
//'
//' @section Derivation:
//' 1. Since \eqn{\operatorname{Cov}(u,d)=G}, the regression coefficient
//'    `gain` is \eqn{A=G(G+V)^{-1}}. Use the block precision `Q` and
//'    add `sh` \eqn{=Ad} to `base`.
//' 2. The residual \eqn{u-Ad=(I-A)u-Ae} is uncorrelated with \eqn{d},
//'    hence independent under joint normality. With `comp` \eqn{B=I-A},
//'    `GV` and `CG` give the row dot products for
//' \deqn{\operatorname{Var}(u_i\mid d)=(AVA^\top+BGB^\top)_{ii}=(G-AG)_{ii}.}
//'
//' @section What must not change:
//' Only the total covariance needs an inverse. Retain zero latent
//' variances and exclude fresh sampling noise.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-maths-native-selection.R`
//' * `maths/checks/native-gaussian.wl`
//' @noRd
extern "C" SEXP rm_mv_cond_moments(SEXP base_s, SEXP delta_s, SEXP V_s, SEXP kernels_s,
                                   SEXP weights_s, SEXP tau_s, SEXP owner_s, SEXP part_s) {
  if (TYPEOF(base_s) != REALSXP || !Rf_isMatrix(base_s) ||
      TYPEOF(delta_s) != REALSXP || !Rf_isMatrix(delta_s)) {
    Rf_error("Invalid arguments to rm_mv_cond_moments.");
  }
  const int n = Rf_nrows(base_s);
  const int N = Rf_ncols(base_s);
  if (Rf_nrows(delta_s) != n || Rf_ncols(delta_s) != N) {
    Rf_error("Dimension mismatch in rm_mv_cond_moments.");
  }
  const MvInputs mv = parse_mv_inputs(n, N, V_s, kernels_s, weights_s, tau_s, owner_s);
  const std::vector<BlockSlice> blocks = slice_blocks(mv, part_s);

  SEXP ans_mean = PROTECT(Rf_allocMatrix(REALSXP, n, N));
  SEXP ans_var = PROTECT(Rf_allocMatrix(REALSXP, n, N));
  double* out_mean = REAL(ans_mean);
  double* out_var = REAL(ans_var);
  const double* base = REAL(base_s);
  const double* delta = REAL(delta_s);
  std::copy(base, base + static_cast<std::size_t>(n) * N, out_mean);
  std::fill(out_var, out_var + static_cast<std::size_t>(n) * N, 0.0);

  int max_k = 1;
  for (const auto& sl : blocks) max_k = std::max(max_k, sl.k);
  std::vector<double> G(static_cast<std::size_t>(max_k) * max_k);
  std::vector<double> M(static_cast<std::size_t>(max_k) * max_k);
  std::vector<double> L(static_cast<std::size_t>(max_k) * max_k);
  std::vector<double> Linv(static_cast<std::size_t>(max_k) * max_k);
  std::vector<double> Q(static_cast<std::size_t>(max_k) * max_k);
  std::vector<double> gain(static_cast<std::size_t>(max_k) * max_k);
  std::vector<double> comp(static_cast<std::size_t>(max_k) * max_k);
  std::vector<double> GV(static_cast<std::size_t>(max_k) * max_k);
  std::vector<double> CG(static_cast<std::size_t>(max_k) * max_k);
  std::vector<double> tau_buf(max_k);

  for (const auto& sl : blocks) {
    const int k = sl.k;
    for (int i = 0; i < n; ++i) {
      if ((i & 1023) == 0) R_CheckUserInterrupt();
      assemble_block_cov(mv, sl, i, false, G.data(), tau_buf.data());
      for (int t = 0; t < k * k; ++t) M[t] = G[t] + sl.Vb[t];
      if (!chol_lower(M.data(), L.data(), k)) {
        UNPROTECT(2);
        return make_err_list("precision", i + 1, 0.0);
      }
      const double rc = block_rcond1(M.data(), L.data(), Linv.data(), Q.data(), k);
      if (!std::isfinite(rc) || rc <= 2e-10) {
        UNPROTECT(2);
        return make_err_list("precision", i + 1, rc);
      }
      if (k <= 2) {
        invert_lower(L.data(), Linv.data(), k);
        precision_from_linv(Linv.data(), Q.data(), k);
      }
      // gain = G * Q, comp = I - gain
      for (int r = 0; r < k; ++r) {
        for (int c = 0; c < k; ++c) {
          double s = 0.0;
          for (int t = 0; t < k; ++t) s += G[r * k + t] * Q[t * k + c];
          gain[r * k + c] = s;
          comp[r * k + c] = (r == c ? 1.0 : 0.0) - s;
        }
      }
      // shift = gain * delta_b; var = rowSums((gain*V)*gain) + rowSums((comp*G)*comp)
      for (int r = 0; r < k; ++r) {
        double sh = 0.0;
        for (int c = 0; c < k; ++c) {
          sh += gain[r * k + c] * delta[i + static_cast<std::size_t>(sl.rows[c]) * n];
          double gv = 0.0, cg = 0.0;
          for (int t = 0; t < k; ++t) {
            gv += gain[r * k + t] * sl.Vb[t * k + c];
            cg += comp[r * k + t] * G[t * k + c];
          }
          GV[r * k + c] = gv;
          CG[r * k + c] = cg;
        }
        double vr = 0.0;
        for (int c = 0; c < k; ++c) {
          vr += GV[r * k + c] * gain[r * k + c] + CG[r * k + c] * comp[r * k + c];
        }
        const double v_scale = std::max(1.0, std::max(std::abs(G[r * k + r]), std::abs(sl.Vb[r * k + r])));
        if (vr < 0.0 && vr >= -1e-12 * v_scale) vr = 0.0;
        if (!std::isfinite(vr) || vr < 0.0) {
          UNPROTECT(2);
          return make_err_list("unresolved_var", i + 1, vr);
        }
        const int gr = sl.rows[r];
        out_mean[i + static_cast<std::size_t>(gr) * n] = base[i + static_cast<std::size_t>(gr) * n] + sh;
        out_var[i + static_cast<std::size_t>(gr) * n] = vr;
      }
    }
  }

  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SEXP nms = PROTECT(Rf_allocVector(STRSXP, 2));
  SET_STRING_ELT(nms, 0, Rf_mkChar("mean"));
  SET_STRING_ELT(nms, 1, Rf_mkChar("variance"));
  Rf_setAttrib(out, R_NamesSymbol, nms);
  SET_VECTOR_ELT(out, 0, ans_mean);
  SET_VECTOR_ELT(out, 1, ans_var);
  UNPROTECT(4);
  return out;
}

// ---------------------------------------------------------------------------
// 4. rm_mixture_intervals: safeguarded Newton-Raphson for Gaussian + point mix
// ---------------------------------------------------------------------------
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Equal-mass predictive intervals
//'
//' Inverts the predictive distribution used in pooled summaries.
//'
//' @section Model and estimand of equal-mass predictive intervals:
//' In each column of `.mixture_intervals()` choose one of `n` draws uniformly
//' and set \eqn{Y=m_i+t_i Z}, \eqn{Z\sim N(0,1)}. Return the first value at
//' which the CDF reaches \eqn{p} for \eqn{0<p<1}, with support limits at the endpoints.
//'
//' @section Derivation:
//' 1. Write \eqn{z_i=(x-m_i)/t_i} for positive scales. Then
//' \deqn{nF(x)=\sum_{t_i>0}\Phi(z_i)+\sum_{t_i=0}1\{m_i\le x\}.}
//'    With only atoms return sorted position \eqn{\lceil np\rceil}, testing
//'    empirical fractions directly for equality.
//' 2. Below the smallest component quantile no component reaches the target.
//'    At the largest all do. Use these extrema of `q_buf` to bracket the root.
//' 3. For nonnegative `z` count one minus the upper tail. `n_above`
//'    counts these normal components and `n_pt_le` the included atoms.
//'    The residual is
//'    `err` \eqn{=n_{\rm above}+n_{\rm pt,le}-np+\mathrm{tail\_lo}-\mathrm{tail\_hi}}.
//'    The first pass neglects tails at and beyond ten SDs.
//'    When integer counts balance and tails are tiny, compare their log sums.
//' 4. Between jumps `sum_pdf` is \eqn{\sum_{t_i>0}\phi(z_i)/t_i}.
//'    Use the Newton step within the bracket or bisect, moving `right`
//'    leftward whenever the CDF reaches the target. Return that upper endpoint.
//'
//' @section What must not change:
//' Keep atom multiplicities and the first crossing. Output transformations
//' belong to the caller.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-maths-prediction.R`
//' * `tests/testthat/test-phase-ab-regressions.R`
//' @noRd
extern "C" SEXP rm_mixture_intervals(SEXP loc_s, SEXP scale_s, SEXP probs_s) {
  if (TYPEOF(loc_s) != REALSXP || !Rf_isMatrix(loc_s) ||
      TYPEOF(scale_s) != REALSXP || !Rf_isMatrix(scale_s) ||
      TYPEOF(probs_s) != REALSXP) {
    Rf_error("Invalid arguments to rm_mixture_intervals.");
  }
  const int n = Rf_nrows(loc_s);
  const int K = Rf_ncols(loc_s);
  const int P = Rf_length(probs_s);
  if (n < 1 || Rf_nrows(scale_s) != n || Rf_ncols(scale_s) != K) {
    Rf_error("Dimension mismatch in rm_mixture_intervals.");
  }
  const double* loc = REAL(loc_s);
  const double* scl = REAL(scale_s);
  const double* probs = REAL(probs_s);

  SEXP out_s = PROTECT(Rf_allocMatrix(REALSXP, K, P));
  double* out = REAL(out_s);

  std::vector<double> mu_n, inv_tau_n, mu_p, q_buf;
  mu_n.reserve(n);
  inv_tau_n.reserve(n);
  mu_p.reserve(n);
  q_buf.resize(n);

  std::vector<int> ord_p(P);
  for (int pi = 0; pi < P; ++pi) ord_p[pi] = pi;
  std::sort(ord_p.begin(), ord_p.end(), [&](int a, int b) { return probs[a] < probs[b]; });

  for (int j = 0; j < K; ++j) {
    if ((j & 15) == 0) R_CheckUserInterrupt();
    const double* mcol = loc + static_cast<std::size_t>(j) * n;
    const double* tcol = scl + static_cast<std::size_t>(j) * n;
    mu_n.clear();
    inv_tau_n.clear();
    mu_p.clear();
    for (int i = 0; i < n; ++i) {
      if (tcol[i] > 0.0) {
        mu_n.push_back(mcol[i]);
        inv_tau_n.push_back(1.0 / tcol[i]);
      } else {
        mu_p.push_back(mcol[i]);
      }
    }
    const int n_norm = static_cast<int>(mu_n.size());
    const int n_pt = static_cast<int>(mu_p.size());
    if (n_pt > 1) std::sort(mu_p.begin(), mu_p.end());

    bool have_prev = false;
    double prev_root = -std::numeric_limits<double>::infinity();
    for (int oi = 0; oi < P; ++oi) {
      const int pi = ord_p[oi];
      const double p = probs[pi];
      double& dest = out[j + static_cast<std::size_t>(pi) * K];
      if (p == 0.0 || p == 1.0) {
        if (n_norm > 0) {
          dest = (p == 0.0) ? R_NegInf : R_PosInf;
          continue;
        }
        dest = (p == 0.0) ? mu_p.front() : mu_p.back();
        continue;
      }
      if (n_norm == 0) {
        // R type = 1 quantile on sorted mu_p, with round-trip empirical fraction check
        // so 1-ULP p*n drift (e.g. 0.55*100 > 55) returns the exact generalized inverse.
        const int k_round = static_cast<int>(std::llround(p * static_cast<double>(n_pt)));
        int idx;
        if (k_round >= 1 && k_round <= n_pt &&
            static_cast<double>(k_round) / static_cast<double>(n_pt) == p) {
          idx = k_round - 1;
        } else {
          idx = std::max(0, std::min(n_pt - 1, static_cast<int>(std::ceil(p * static_cast<double>(n_pt))) - 1));
        }
        dest = mu_p[idx];
        continue;
      }
      const double zp = Rf_qnorm5(p, 0.0, 1.0, 1, 0);
      double left = std::numeric_limits<double>::infinity();
      double right = -std::numeric_limits<double>::infinity();
      for (int i = 0; i < n; ++i) {
        const double q = (tcol[i] > 0.0) ? (mcol[i] + zp * tcol[i]) : mcol[i];
        q_buf[i] = q;
        if (q < left) left = q;
        if (q > right) right = q;
      }
      if (have_prev && prev_root > left) {
        left = std::min(prev_root, right);
      }
      if (left == right) {
        dest = right;
        prev_root = right;
        have_prev = true;
        continue;
      }
      // Initial guess: median of individual p-quantiles (already near the root!)
      std::nth_element(q_buf.begin(), q_buf.begin() + n / 2, q_buf.end());
      double x = q_buf[n / 2];
      if (!(x > left && x < right)) x = 0.5 * left + 0.5 * right;

      const double target_n = p * static_cast<double>(n);
      double prev_abs_err = std::numeric_limits<double>::infinity();
      double last_bisect_width = right - left;
      int since_bisect = 0;
      int n_forced_bisect = 0;
      double root = right;
      std::vector<double> log_lo_buf, log_hi_buf;
      for (int step = 0; step < 150; ++step) {
        int n_above = 0;
        double tail_lo = 0.0;
        double tail_hi = 0.0;
        double sum_pdf = 0.0;
        for (int k = 0; k < n_norm; ++k) {
          const double inv_t = inv_tau_n[k];
          const double z = (x - mu_n[k]) * inv_t;
          if (z >= 0.0) {
            ++n_above;
            if (z < 10.0) {
              tail_hi += 0.5 * std::erfc(z * kInvSqrt2);
              sum_pdf += inv_t * std::exp(-0.5 * z * z);
            }
          } else if (z > -10.0) {
            tail_lo += 0.5 * std::erfc(-z * kInvSqrt2);
            sum_pdf += inv_t * std::exp(-0.5 * z * z);
          }
        }
        int n_pt_le = 0;
        if (n_pt > 0) {
          n_pt_le = static_cast<int>(
              std::upper_bound(mu_p.begin(), mu_p.end(), x) - mu_p.begin());
        }
        sum_pdf *= kInvSqrt2Pi;
        // Exact cancellation-free residual: F(x)*n - p*n = (n_above + n_pt_le - p*n) + tail_lo - tail_hi.
        // Round-trip empirical fraction check avoids 1-ULP p*n drift (e.g. 0.55*100 vs 55).
        const int k_count = n_above + n_pt_le;
        const bool is_exact_tie = (static_cast<double>(k_count) / static_cast<double>(n) == p);
        const double int_diff = is_exact_tie ? 0.0 : (static_cast<double>(k_count) - target_n);
        const double err = int_diff + (tail_lo - tail_hi);
        bool used_tiebreaker = false;
        bool ge_target;
        if (int_diff == 0.0 && std::max(tail_lo, tail_hi) < 1e-16) {
          // Exact log-sum-exp comparison of opposing Gaussian tails (preserves component multiplicity).
          used_tiebreaker = true;
          log_lo_buf.clear();
          log_hi_buf.clear();
          for (int k = 0; k < n_norm; ++k) {
            const double z = (x - mu_n[k]) * inv_tau_n[k];
            if (z >= 0.0) log_hi_buf.push_back(log_norm_tail_neg(-z));
            else log_lo_buf.push_back(log_norm_tail_neg(z));
          }
          const double lse_lo = vec_lse(log_lo_buf);
          const double lse_hi = vec_lse(log_hi_buf);
          ge_target = (lse_lo >= lse_hi);
        } else {
          ge_target = (err >= 0.0);
        }
        const double abs_err = std::abs(err);
        if (ge_target) right = x; else left = x;
        const double width = right - left;
        const double x_tol = 1e-12 * (1.0 + std::abs(left) + std::abs(right));
        if (width <= x_tol) {
          root = right;
          break;
        }
        if (width <= 0.5 * last_bisect_width) {
          last_bisect_width = width;
          since_bisect = 0;
        }
        const int newton_limit = (n_forced_bisect == 0) ? 8 : 2;
        double x_next = 0.5 * left + 0.5 * right;
        bool used_newton = false;
        if (!used_tiebreaker && sum_pdf > 0.0 && std::isfinite(err / sum_pdf)) {
          const double delta = err / sum_pdf;
          const double cand = x - delta;
          if (sum_pdf > 1e-8 && std::abs(delta) <= 0.25 * x_tol && since_bisect < newton_limit) {
            const double nudge = ge_target ? (cand - 0.5 * x_tol) : (cand + 0.5 * x_tol);
            if (nudge > left && nudge < right) {
              x_next = nudge;
              used_newton = true;
            }
          } else if (cand > left && cand < right &&
                     (step < 2 || abs_err < 0.5 * prev_abs_err) &&
                     since_bisect < newton_limit) {
            x_next = cand;
            used_newton = true;
          }
        }
        if (used_newton) {
          ++since_bisect;
        } else {
          ++n_forced_bisect;
          since_bisect = 0;
          last_bisect_width = width;
        }
        if (x_next == left || x_next == right) {
          root = right;
          break;
        }
        prev_abs_err = abs_err;
        x = x_next;
        root = right;
      }
      if (have_prev && root < prev_root) root = prev_root;
      prev_root = root;
      have_prev = true;
      dest = root;
    }
  }

  UNPROTECT(1);
  return out_s;
}

// ---------------------------------------------------------------------------
// 5. rm_normal_selection_loglik: vectorized normal + univariate selection ll
// ---------------------------------------------------------------------------
// Helper: compute selection log normalizer for one observation using C = n_bins - 1
// erfc evaluations when outer endpoints are +/-Inf, with exact log-space fallback.
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The post-fit row log normalizer
//'
//' Integrates publication weights for `rm_normal_selection_loglik()` and `rm_normal_selection_cond_loglik()`.
//'
//' @section Model and estimand of the post-fit row log normalizer:
//' For signed outcome \eqn{X\sim N(m,s^2)} with `sm` \eqn{=m} and
//' `inv_sd` \eqn{=1/s}, compute the log expectation of the step weights
//' `omega` at the specified draw.
//'
//' @section Derivation:
//' 1. Each weight multiplies the probability between `lo_buf` and `hi_buf`.
//'    Standardize both endpoints. The normal scale cancels the Jacobian.
//' \deqn{A=\sum_b\omega_b[\Phi((h_b-m)/s)-\Phi((l_b-m)/s)].}
//' 2. With open ends reuse adjacent tails, starting with the survival
//'    probability at the first lower edge. Use reflected differences on
//'    the right. For tiny `norm` sum log weights plus log interval masses
//'    from `log_phi_interval_cpp()` relative to their largest term.
//'
//' @section What must not change:
//' Zero-weight bins contribute nothing. A zero total cannot define the
//' selected law.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-maths-native-selection.R`
//' * `tests/testthat/test-phase-ab-regressions.R`
//' @noRd
inline bool eval_selection_log_norm(double sm, double inv_sd, int n_bins, bool open_ends,
                                    const double* hi_buf, const double* lo_buf,
                                    const double* omega, int row_idx, std::size_t n_rows,
                                    double* lt_buf, double& log_norm_out, double& raw_norm_out) {
  double norm = 0.0;
  if (open_ends && n_bins >= 2) {
    const int C = n_bins - 1;
    const double z0 = (lo_buf[0] - sm) * inv_sd;
    double sf_prev, cdf_prev;
    if (z0 > 0.0) {
      sf_prev = 0.5 * std::erfc(z0 * kInvSqrt2);
      cdf_prev = 1.0 - sf_prev;
    } else {
      cdf_prev = 0.5 * std::erfc(-z0 * kInvSqrt2);
      sf_prev = 1.0 - cdf_prev;
    }
    norm = omega[row_idx] * sf_prev;
    for (int c = 1; c < C; ++c) {
      const double zc = (lo_buf[c] - sm) * inv_sd;
      double sf_c, cdf_c;
      if (zc > 0.0) {
        sf_c = 0.5 * std::erfc(zc * kInvSqrt2);
        cdf_c = 1.0 - sf_c;
      } else {
        cdf_c = 0.5 * std::erfc(-zc * kInvSqrt2);
        sf_c = 1.0 - cdf_c;
      }
      const double p = (zc > 0.0) ? (sf_c - sf_prev) : (cdf_prev - cdf_c);
      if (p > 0.0) norm += omega[row_idx + static_cast<std::size_t>(c) * n_rows] * p;
      sf_prev = sf_c;
      cdf_prev = cdf_c;
    }
    norm += omega[row_idx + static_cast<std::size_t>(C) * n_rows] * cdf_prev;
  } else {
    for (int b = 0; b < n_bins; ++b) {
      const double wb = omega[row_idx + static_cast<std::size_t>(b) * n_rows];
      if (wb == 0.0) continue;
      const double lo = (lo_buf[b] - sm) * inv_sd;
      const double hi = (hi_buf[b] - sm) * inv_sd;
      double prob;
      if (lo > 0.0) {
        prob = 0.5 * (std::erfc(lo * kInvSqrt2) - std::erfc(hi * kInvSqrt2));
      } else {
        prob = 0.5 * (std::erfc(-hi * kInvSqrt2) - std::erfc(-lo * kInvSqrt2));
      }
      norm += wb * prob;
    }
  }
  raw_norm_out = norm;
  if (norm > 1e-300) {
    log_norm_out = std::log(norm);
    return std::isfinite(log_norm_out);
  }
  double max_lt = R_NegInf;
  for (int b = 0; b < n_bins; ++b) {
    const double wb = omega[row_idx + static_cast<std::size_t>(b) * n_rows];
    if (!(wb > 0.0)) {
      lt_buf[b] = R_NegInf;
      continue;
    }
    const double lo = (lo_buf[b] - sm) * inv_sd;
    const double hi = (hi_buf[b] - sm) * inv_sd;
    const double lp = log_phi_interval_cpp(lo, hi);
    lt_buf[b] = std::isfinite(lp) ? (std::log(wb) + lp) : R_NegInf;
    if (lt_buf[b] > max_lt) max_lt = lt_buf[b];
  }
  if (!std::isfinite(max_lt)) return false;
  double s_exp = 0.0;
  for (int b = 0; b < n_bins; ++b) {
    if (lt_buf[b] > R_NegInf) s_exp += std::exp(lt_buf[b] - max_lt);
  }
  log_norm_out = max_lt + std::log(s_exp);
  return std::isfinite(log_norm_out);
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The conditional Gaussian row log likelihood
//'
//' Scores the original observations one row and one draw at a time.
//'
//' @section Model and estimand of the conditional Gaussian row log likelihood:
//' Given retained effects and a draw in `.normal_conditional()`, let
//' \eqn{Y_i\sim N(m_i,v_i)} before selection with `loc` \eqn{m_i} and
//' \eqn{v_i=\mathrm{se}_i^2+\mathrm{within}_i^2}. Publication tilts this
//' density by a relative weight \eqn{h_i} on the oriented outcome. Return
//' each normalized log density times the observation power \eqn{a_i}.
//'
//' @section Derivation:
//' 1. `region` selects \eqn{w_i=h_i(dy_i)} for direction \eqn{d=\pm1}.
//'    `eval_selection_log_norm()` uses \eqn{dm_i}, SD \eqn{\sqrt{v_i}} and
//'    z cuts multiplied by the sampling SE to get \eqn{\log A_i=\log E[h_i(dY_i)]}.
//'    Reflection has unit absolute Jacobian.
//' 2. The normal density includes the reciprocal SD. With `r` \eqn{=y_i-m_i},
//'    `out_j` receives
//' \deqn{a_i[-\tfrac12(\log(2\pi)+\log v_i+r^2/v_i)+\log w_i-\log A_i].}
//'
//' @section What must not change:
//' For exempt or ordinary rows both selection terms vanish. `obs_w`
//' powers the complete factor.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-maths-native-selection.R`
//' * `tests/testthat/test-phase-ab-regressions.R`
//' @noRd
extern "C" SEXP rm_normal_selection_loglik(SEXP y_s, SEXP se_s, SEXP loc_s, SEXP within_s,
                                           SEXP z_cuts_s, SEXP sign_s, SEXP exempt_s,
                                           SEXP region_s, SEXP omega_s, SEXP obs_w_s) {
  if (TYPEOF(y_s) != REALSXP || TYPEOF(se_s) != REALSXP ||
      TYPEOF(loc_s) != REALSXP || !Rf_isMatrix(loc_s) ||
      TYPEOF(within_s) != REALSXP || !Rf_isMatrix(within_s)) {
    Rf_error("Invalid arguments to rm_normal_selection_loglik.");
  }
  const int n = Rf_nrows(loc_s);
  const int N = Rf_ncols(loc_s);
  if (Rf_length(y_s) != N || Rf_length(se_s) != N ||
      Rf_nrows(within_s) != n || Rf_ncols(within_s) != N) {
    Rf_error("Dimension mismatch in rm_normal_selection_loglik.");
  }
  const double* y = REAL(y_s);
  const double* se = REAL(se_s);
  const double* loc = REAL(loc_s);
  const double* within = REAL(within_s);

  const bool has_sel = !Rf_isNull(z_cuts_s);
  int n_bins = 0;
  bool open_ends = false;
  const double* z_cuts = nullptr;
  double sgn = 1.0;
  const int* exempt = nullptr;
  const int* region = nullptr;
  const double* omega = nullptr;
  if (has_sel) {
    if (TYPEOF(z_cuts_s) != REALSXP || Rf_length(z_cuts_s) < 3 ||
        TYPEOF(sign_s) != REALSXP || Rf_length(sign_s) != 1 ||
        TYPEOF(exempt_s) != LGLSXP || Rf_length(exempt_s) != N ||
        TYPEOF(region_s) != INTSXP || Rf_length(region_s) != N ||
        TYPEOF(omega_s) != REALSXP || !Rf_isMatrix(omega_s) || Rf_nrows(omega_s) != n) {
      Rf_error("Invalid selection inputs to rm_normal_selection_loglik.");
    }
    n_bins = Rf_length(z_cuts_s) - 1;
    if (Rf_ncols(omega_s) != n_bins) Rf_error("Omega column mismatch in rm_normal_selection_loglik.");
    z_cuts = REAL(z_cuts_s);
    open_ends = (z_cuts[0] == R_PosInf && z_cuts[n_bins] == R_NegInf);
    sgn = REAL(sign_s)[0];
    exempt = LOGICAL(exempt_s);
    region = INTEGER(region_s);
    omega = REAL(omega_s);
  }
  const double* obs_w = nullptr;
  if (!Rf_isNull(obs_w_s)) {
    if (TYPEOF(obs_w_s) != REALSXP || Rf_length(obs_w_s) != N) {
      Rf_error("Invalid obs_w in rm_normal_selection_loglik.");
    }
    obs_w = REAL(obs_w_s);
  }

  SEXP ll_s = PROTECT(Rf_allocMatrix(REALSXP, n, N));
  double* ll = REAL(ll_s);

  std::vector<double> hi_buf, lo_buf, lt_buf;
  if (has_sel) {
    hi_buf.resize(n_bins);
    lo_buf.resize(n_bins);
    lt_buf.resize(n_bins);
  }

  for (int j = 0; j < N; ++j) {
    const double yj = y[j];
    const double sej = se[j];
    const double se2 = sej * sej;
    const double w_obs = obs_w ? obs_w[j] : 1.0;
    const double* loc_j = loc + static_cast<std::size_t>(j) * n;
    const double* wit_j = within + static_cast<std::size_t>(j) * n;
    double* out_j = ll + static_cast<std::size_t>(j) * n;

    const bool sel_j = has_sel && (exempt[j] == 0);
    int reg_j = 0;
    if (sel_j) {
      reg_j = region[j] - 1;
      if (reg_j < 0 || reg_j >= n_bins) {
        UNPROTECT(1);
        Rf_error("Region index out of bounds in rm_normal_selection_loglik.");
      }
      for (int b = 0; b < n_bins; ++b) {
        hi_buf[b] = z_cuts[b] * sej;
        lo_buf[b] = z_cuts[b + 1] * sej;
      }
    }

    for (int i = 0; i < n; ++i) {
      const double m = loc_j[i];
      const double w = wit_j[i];
      const double v = w * w + se2;
      double val;
      if (v > 0.0 && std::isfinite(v)) {
        const double r = yj - m;
        val = -0.5 * (kLog2Pi + std::log(v) + (r * r) / v);
      } else {
        val = Rf_dnorm4(yj, m, std::sqrt(v), 1);
      }
      if (sel_j) {
        const double inv_sd = 1.0 / std::sqrt(v);
        double log_norm = 0.0, raw_norm = 0.0;
        if (!eval_selection_log_norm(sgn * m, inv_sd, n_bins, open_ends,
                                     hi_buf.data(), lo_buf.data(), omega,
                                     i, static_cast<std::size_t>(n), lt_buf.data(),
                                     log_norm, raw_norm)) {
          UNPROTECT(1);
          return make_err_list("selection_normalizer", i + 1, raw_norm);
        }
        const double w_reg = omega[i + static_cast<std::size_t>(reg_j) * n];
        val += std::log(w_reg) - log_norm;
      }
      out_j[i] = obs_w ? (val * w_obs) : val;
    }
  }

  UNPROTECT(1);
  return ll_s;
}

// ---------------------------------------------------------------------------
// 5b. rm_normal_selection_cond_loglik: zero-allocation summed conditional loglik
//     for qCMDE/IWMDE ordinate evaluations across candidate grids.
//     mode 0: loc = base_loc[r, j] + delta[e] * shift[r, j], within = base_within[r, j]
//     mode 1: loc = base_loc[r, j], within = delta[e]
//     mode 2: loc = base_loc[r, j], within = base_within[r, j] * delta[e]
//     mode 3: loc = base_loc[r, j], within = base_within[r, j] * exp(delta[e] * shift[r, j])
// ---------------------------------------------------------------------------
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The conditional ordinate likelihood
//'
//' Evaluates the candidate grid prepared by `.ordinate_plan()`.
//'
//' @section Model and estimand of the conditional ordinate likelihood:
//' For each candidate `e` return the sum over observations of the log
//' factors in `rm_normal_selection_loglik()` at the modified parameter,
//' holding the other coordinates of draw `idx[e]` fixed.
//'
//' @section Derivation:
//' 1. Write \eqn{m,t} for `base_loc` and `base_within`, \eqn{d} for
//'    `delta[e]` and \eqn{b} for `shift`. The four modes supply
//' \deqn{(m',t')=(m+db,t),\quad(m,d),\quad(m,td),\quad(m,t\exp(db)),}
//'    respectively for a location shift, replacement SD, SD multiplier or
//'    log-scale shift.
//' 2. Substitute \eqn{m'} and \eqn{v'=\mathrm{se}^2+(t')^2} in both the
//'    Gaussian and selection integral. Mode zero can reuse the variance,
//'    normal constant and observed log weight. Sum the powered terms in `out`.
//'
//' @section What must not change:
//' A new location changes the normalizer even if the variance is unchanged.
//' This is a likelihood evaluation, so changing the proposed coordinate
//' adds no prior or transformation Jacobian here.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-phase-ab-regressions.R`
//' @noRd
extern "C" SEXP rm_normal_selection_cond_loglik(
    SEXP y_s, SEXP se_s, SEXP base_loc_s, SEXP base_within_s,
    SEXP idx_s, SEXP delta_s, SEXP shift_s, SEXP mode_s,
    SEXP z_cuts_s, SEXP sign_s, SEXP exempt_s, SEXP region_s,
    SEXP omega_s, SEXP obs_w_s) {
  if (TYPEOF(y_s) != REALSXP || TYPEOF(se_s) != REALSXP ||
      TYPEOF(base_loc_s) != REALSXP || !Rf_isMatrix(base_loc_s) ||
      TYPEOF(base_within_s) != REALSXP || !Rf_isMatrix(base_within_s) ||
      TYPEOF(idx_s) != INTSXP || TYPEOF(delta_s) != REALSXP ||
      TYPEOF(mode_s) != INTSXP || Rf_length(mode_s) != 1) {
    Rf_error("Invalid arguments to rm_normal_selection_cond_loglik.");
  }
  const int n = Rf_nrows(base_loc_s);
  const int N = Rf_ncols(base_loc_s);
  const int M = Rf_length(idx_s);
  const int mode = INTEGER(mode_s)[0];
  if (Rf_length(y_s) != N || Rf_length(se_s) != N ||
      Rf_nrows(base_within_s) != n || Rf_ncols(base_within_s) != N ||
      Rf_length(delta_s) != M || mode < 0 || mode > 3) {
    Rf_error("Dimension or mode mismatch in rm_normal_selection_cond_loglik.");
  }
  const double* shift = nullptr;
  if (mode == 0 || mode == 3) {
    if (TYPEOF(shift_s) != REALSXP || !Rf_isMatrix(shift_s) ||
        Rf_nrows(shift_s) != n || Rf_ncols(shift_s) != N) {
      Rf_error("Invalid shift matrix in rm_normal_selection_cond_loglik.");
    }
    shift = REAL(shift_s);
  }
  const double* y = REAL(y_s);
  const double* se = REAL(se_s);
  const double* base_loc = REAL(base_loc_s);
  const double* base_within = REAL(base_within_s);
  const int* idx = INTEGER(idx_s);
  const double* delta = REAL(delta_s);

  const bool has_sel = !Rf_isNull(z_cuts_s);
  int n_bins = 0;
  bool open_ends = false;
  const double* z_cuts = nullptr;
  double sgn = 1.0;
  const int* exempt = nullptr;
  const int* region = nullptr;
  const double* omega = nullptr;
  if (has_sel) {
    if (TYPEOF(z_cuts_s) != REALSXP || Rf_length(z_cuts_s) < 3 ||
        TYPEOF(sign_s) != REALSXP || Rf_length(sign_s) != 1 ||
        TYPEOF(exempt_s) != LGLSXP || Rf_length(exempt_s) != N ||
        TYPEOF(region_s) != INTSXP || Rf_length(region_s) != N ||
        TYPEOF(omega_s) != REALSXP || !Rf_isMatrix(omega_s) || Rf_nrows(omega_s) != n) {
      Rf_error("Invalid selection inputs to rm_normal_selection_cond_loglik.");
    }
    n_bins = Rf_length(z_cuts_s) - 1;
    if (Rf_ncols(omega_s) != n_bins) Rf_error("Omega column mismatch in rm_normal_selection_cond_loglik.");
    z_cuts = REAL(z_cuts_s);
    open_ends = (z_cuts[0] == R_PosInf && z_cuts[n_bins] == R_NegInf);
    sgn = REAL(sign_s)[0];
    exempt = LOGICAL(exempt_s);
    region = INTEGER(region_s);
    omega = REAL(omega_s);
  }
  const double* obs_w = nullptr;
  if (!Rf_isNull(obs_w_s)) {
    if (TYPEOF(obs_w_s) != REALSXP || Rf_length(obs_w_s) != N) {
      Rf_error("Invalid obs_w in rm_normal_selection_cond_loglik.");
    }
    obs_w = REAL(obs_w_s);
  }

  // Validate idx and track active row span for mode 0 variance precomputation.
  int r_min = n, r_max = -1;
  for (int e = 0; e < M; ++e) {
    const int r = idx[e] - 1;
    if (r < 0 || r >= n) Rf_error("Row index out of bounds in rm_normal_selection_cond_loglik.");
    if (r < r_min) r_min = r;
    if (r > r_max) r_max = r;
  }

  SEXP out_s = PROTECT(Rf_allocVector(REALSXP, M));
  double* out = REAL(out_s);
  if (M <= 0) {
    UNPROTECT(1);
    return out_s;
  }
  std::fill(out, out + static_cast<std::size_t>(M), 0.0);

  std::vector<double> hi_buf, lo_buf, lt_buf;
  if (has_sel) {
    hi_buf.resize(n_bins);
    lo_buf.resize(n_bins);
    lt_buf.resize(n_bins);
  }

  const int r_span = (r_max >= r_min) ? (r_max - r_min + 1) : 0;
  const bool precomp_var = (mode == 0 && r_span > 0 && r_span <= M / 2);
  std::vector<double> inv_v_row, inv_sd_row, base_c_row, log_wreg_row;
  if (precomp_var) {
    inv_v_row.resize(r_span);
    inv_sd_row.resize(r_span);
    base_c_row.resize(r_span);
    if (has_sel) log_wreg_row.resize(r_span);
  }

  for (int j = 0; j < N; ++j) {
    const double yj = y[j];
    const double sej = se[j];
    const double se2 = sej * sej;
    const double w_obs = obs_w ? obs_w[j] : 1.0;
    const double* loc_j = base_loc + static_cast<std::size_t>(j) * n;
    const double* wit_j = base_within + static_cast<std::size_t>(j) * n;
    const double* sh_j = shift ? (shift + static_cast<std::size_t>(j) * n) : nullptr;

    const bool sel_j = has_sel && (exempt[j] == 0);
    int reg_j = 0;
    if (sel_j) {
      reg_j = region[j] - 1;
      if (reg_j < 0 || reg_j >= n_bins) {
        UNPROTECT(1);
        Rf_error("Region index out of bounds in rm_normal_selection_cond_loglik.");
      }
      for (int b = 0; b < n_bins; ++b) {
        hi_buf[b] = z_cuts[b] * sej;
        lo_buf[b] = z_cuts[b + 1] * sej;
      }
    }

    if (precomp_var) {
      const double* omega_reg = sel_j ? (omega + static_cast<std::size_t>(reg_j) * n) : nullptr;
      for (int k = 0; k < r_span; ++k) {
        const int r = r_min + k;
        const double w = wit_j[r];
        const double v = w * w + se2;
        if (v > 0.0 && std::isfinite(v)) {
          inv_v_row[k] = 1.0 / v;
          inv_sd_row[k] = std::sqrt(inv_v_row[k]);
          base_c_row[k] = -0.5 * (kLog2Pi + std::log(v));
        } else {
          inv_v_row[k] = -1.0;
          inv_sd_row[k] = 1.0 / std::sqrt(v);
          base_c_row[k] = 0.0;
        }
        if (sel_j) log_wreg_row[k] = std::log(omega_reg[r]);
      }
      for (int e = 0; e < M; ++e) {
        const int r = idx[e] - 1;
        const int k = r - r_min;
        const double m = loc_j[r] + delta[e] * sh_j[r];
        const double iv = inv_v_row[k];
        double val;
        if (iv > 0.0) {
          const double diff = yj - m;
          val = base_c_row[k] - 0.5 * (diff * diff) * iv;
        } else {
          const double w = wit_j[r];
          val = Rf_dnorm4(yj, m, std::sqrt(w * w + se2), 1);
        }
        if (sel_j) {
          double log_norm = 0.0, raw_norm = 0.0;
          if (!eval_selection_log_norm(sgn * m, inv_sd_row[k], n_bins, open_ends,
                                       hi_buf.data(), lo_buf.data(), omega,
                                       r, static_cast<std::size_t>(n), lt_buf.data(),
                                       log_norm, raw_norm)) {
            UNPROTECT(1);
            return make_err_list("selection_normalizer", e + 1, raw_norm);
          }
          val += log_wreg_row[k] - log_norm;
        }
        out[e] += obs_w ? (val * w_obs) : val;
      }
    } else {
      for (int e = 0; e < M; ++e) {
        const int r = idx[e] - 1;
        double m = loc_j[r];
        double w = wit_j[r];
        if (mode == 0) {
          m += delta[e] * sh_j[r];
        } else if (mode == 1) {
          w = delta[e];
        } else if (mode == 2) {
          w *= delta[e];
        } else {
          w *= std::exp(delta[e] * sh_j[r]);
        }
        const double v = w * w + se2;
        double val;
        if (v > 0.0 && std::isfinite(v)) {
          const double diff = yj - m;
          val = -0.5 * (kLog2Pi + std::log(v) + (diff * diff) / v);
        } else {
          val = Rf_dnorm4(yj, m, std::sqrt(v), 1);
        }
        if (sel_j) {
          const double inv_sd = 1.0 / std::sqrt(v);
          double log_norm = 0.0, raw_norm = 0.0;
          if (!eval_selection_log_norm(sgn * m, inv_sd, n_bins, open_ends,
                                       hi_buf.data(), lo_buf.data(), omega,
                                       r, static_cast<std::size_t>(n), lt_buf.data(),
                                       log_norm, raw_norm)) {
            UNPROTECT(1);
            return make_err_list("selection_normalizer", e + 1, raw_norm);
          }
          const double w_reg = omega[r + static_cast<std::size_t>(reg_j) * n];
          val += std::log(w_reg) - log_norm;
        }
        out[e] += obs_w ? (val * w_obs) : val;
      }
    }
  }

  UNPROTECT(1);
  return out_s;
}

// ---------------------------------------------------------------------------
// 6. rm_mv_block_score: solve M_i^{-1} residual[i, rows] for one block
// ---------------------------------------------------------------------------
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The Gaussian block location score
//'
//' Applies a single block precision for `.mv_block_score()` and prediction.
//'
//' @section Model and estimand of the Gaussian block location score:
//' For residual \eqn{r=y-m} and fixed outcome covariance \eqn{M} return
//' the score \eqn{\nabla_m\log N(y;m,M)=M^{-1}r} or the same linear map
//' on the supplied right side for conditional prediction. For fitted
//' selection components `.reconstruct_selection()` multiplies this result by
//' each component covariance, using the same original sampling
//' covariance as `rm_mv_cond_moments()`.
//'
//' @section Derivation:
//' 1. Differentiating \eqn{-r^\top M^{-1}r/2} gives the positive sign.
//'    The normal constant and determinant are independent of location.
//' 2. For one row divide by `v`. For two with diagonals `v` and `u` and
//'    covariance `b` use the adjugate divided by \eqn{vu-b^2}. Otherwise
//'    form `Q` as in `block_rcond1()` and apply it to `rhs`.
//'
//' @section What must not change:
//' `res` already contains just the block. Index the covariance and scales
//' with `rows` in that same order.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-phase-ab-regressions.R`
//' @noRd
extern "C" SEXP rm_mv_block_score(SEXP res_s, SEXP V_s, SEXP kernels_s,
                                  SEXP weights_s, SEXP tau_s, SEXP owner_s,
                                  SEXP rows_s) {
  if (TYPEOF(res_s) != REALSXP || !Rf_isMatrix(res_s) ||
      TYPEOF(rows_s) != INTSXP || TYPEOF(V_s) != REALSXP || !Rf_isMatrix(V_s)) {
    Rf_error("Invalid arguments to rm_mv_block_score.");
  }
  const int n = Rf_nrows(res_s);
  const int k = Rf_ncols(res_s);
  if (Rf_length(rows_s) != k || k < 1) {
    Rf_error("Row count mismatch in rm_mv_block_score.");
  }
  const int N = Rf_nrows(V_s);
  const MvInputs mv = parse_mv_inputs(n, N, V_s, kernels_s, weights_s, tau_s, owner_s);

  SEXP part_s = PROTECT(Rf_allocVector(VECSXP, 1));
  SET_VECTOR_ELT(part_s, 0, rows_s);
  const std::vector<BlockSlice> blocks = slice_blocks(mv, part_s);
  UNPROTECT(1);
  const BlockSlice& sl = blocks[0];

  const double* res = REAL(res_s);
  SEXP out_s = PROTECT(Rf_allocMatrix(REALSXP, n, k));
  double* out = REAL(out_s);

  std::vector<double> M(static_cast<std::size_t>(k) * k);
  std::vector<double> L(static_cast<std::size_t>(k) * k);
  std::vector<double> Linv(static_cast<std::size_t>(k) * k);
  std::vector<double> Q(static_cast<std::size_t>(k) * k);
  std::vector<double> tau_buf(k);
  std::vector<double> rhs(k);

  for (int i = 0; i < n; ++i) {
    if ((i & 1023) == 0) R_CheckUserInterrupt();
    assemble_block_cov(mv, sl, i, true, M.data(), tau_buf.data());
    for (int c = 0; c < k; ++c) rhs[c] = res[i + static_cast<std::size_t>(c) * n];
    if (k == 1) {
      const double v = M[0];
      if (!std::isfinite(v) || v <= 0.0) {
        UNPROTECT(1);
        return make_err_list("precision", i + 1, 0.0);
      }
      out[i] = rhs[0] / v;
    } else if (k == 2) {
      const double v = M[0], b = M[2], u = M[3];
      const double det = u * v - b * b;
      const double nm = std::max(std::abs(u), std::abs(v)) + std::abs(b);
      const double rc = (nm > 0.0) ? (det / (nm * nm)) : 0.0;
      if (!std::isfinite(rc) || rc <= 2e-10) {
        UNPROTECT(1);
        return make_err_list("precision", i + 1, rc);
      }
      out[i] = (u * rhs[0] - b * rhs[1]) / det;
      out[i + n] = (v * rhs[1] - b * rhs[0]) / det;
    } else {
      if (!chol_lower(M.data(), L.data(), k)) {
        UNPROTECT(1);
        return make_err_list("precision", i + 1, 0.0);
      }
      const double rc = block_rcond1(M.data(), L.data(), Linv.data(), Q.data(), k);
      if (!std::isfinite(rc) || rc <= 2e-10) {
        UNPROTECT(1);
        return make_err_list("precision", i + 1, rc);
      }
      for (int r = 0; r < k; ++r) {
        double s = 0.0;
        for (int c = 0; c < k; ++c) s += Q[r * k + c] * rhs[c];
        out[i + static_cast<std::size_t>(r) * n] = s;
      }
    }
  }

  UNPROTECT(1);
  return out_s;
}

// ---------------------------------------------------------------------------
// 7. rm_selected_mixture_quantiles & rm_selected_chart_quantiles:
//    fast + cancellation-safe exact quantiles of selected normal mixture
// ---------------------------------------------------------------------------
namespace {

// See `log_norm_interval()` for the model and derivation.
inline double norm_interval_prob_exact(double lo_z, double hi_z) {
  if (!(hi_z > lo_z)) return 0.0;
  if (lo_z >= 0.0) {
    const double a = std::isfinite(lo_z) ? 0.5 * std::erfc(lo_z * kInvSqrt2) : 0.0;
    const double b = std::isfinite(hi_z) ? 0.5 * std::erfc(hi_z * kInvSqrt2) : 0.0;
    return std::max(0.0, a - b);
  }
  if (hi_z <= 0.0) {
    const double a = std::isfinite(hi_z) ? 0.5 * std::erfc(-hi_z * kInvSqrt2) : 0.0;
    const double b = std::isfinite(lo_z) ? 0.5 * std::erfc(-lo_z * kInvSqrt2) : 0.0;
    return std::max(0.0, a - b);
  }
  const double pl = std::isfinite(lo_z) ? 0.5 * std::erfc(-lo_z * kInvSqrt2) : 0.0;
  const double pu = std::isfinite(hi_z) ? 0.5 * std::erfc(hi_z * kInvSqrt2) : 0.0;
  return std::max(0.0, 1.0 - pl - pu);
}

// See `log_norm_interval()` for the model and derivation.
inline double norm_interval_prob_fast(double lo_z, double hi_z) {
  if (!(hi_z > lo_z)) return 0.0;
  if (lo_z >= 10.0 || hi_z <= -10.0) return 0.0;
  if (lo_z <= -10.0 && hi_z >= 10.0) return 1.0;
  return norm_interval_prob_exact(lo_z, hi_z);
}

inline void neumaier_add(double& sum, double& comp, double val) {
  const double t = sum + val;
  if (std::abs(sum) >= std::abs(val)) {
    comp += (sum - t) + val;
  } else {
    comp += (val - t) + sum;
  }
  sum = t;
}

// Core solver shared by rm_selected_mixture_quantiles and rm_selected_chart_quantiles.
// Returns 0 on success, 2 if cdf(hi) < max(probs), 3 if cdf(lo) >= min(probs) with no atom at lo.
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The selected mixture inverse
//'
//' Inverts a piecewise weighted Gaussian mixture with jumps and gaps in its support.
//'
//' @section Model and estimand of the selected mixture inverse:
//' For increasing limits \eqn{b_j}, let component \eqn{i} have normal CDF
//' \eqn{H_i}, density \eqn{f_i} and adjusted coefficients \eqn{a_{ij}}
//' including its mixture mass. Add atoms of mass \eqn{v_k} at \eqn{x_k}.
//' For the resulting unit-mass law return \eqn{\inf\{x:F(x)\ge q\}}.
//'
//' @section Derivation:
//' 1. In bin \eqn{j}, `prefix[j]` holds all earlier continuous mass.
//'    At or below `x`, `pts_le` sums atom masses and `n_pts_le` counts atoms.
//' \deqn{F(x)=\sum_{x_k\le x}v_k+\mathrm{prefix}_j+\sum_i a_{ij}[H_i(x)-H_i(b_j)].}
//' 2. `pdf` is \eqn{\sum_i a_{ij}\phi((x-\mu_i)/s_i)/s_i} away from
//'    boundaries. Use a bracketed Newton step or bisect, retaining equality
//'    on the upper side. A zero-weight bin has constant continuous CDF.
//'    There compare the mass below and above in the ratio \eqn{q:(1-q)},
//'    treating a discrepancy within `plateau_eps` as equality.
//' 3. Near cancellation partition components and atoms by location at `x`.
//'    For total masses \eqn{L,R} on the two sides the residual is
//' \deqn{F(x)-q=(1-q)L-qR+\sum_{\mu_i>x}F_i(x)-\sum_{\mu_i\le x}S_i(x),}
//'    where \eqn{F_i,S_i} include the adjusted component masses. Accumulate
//'    small tails directly. An exact tie in equal-mass counts cancels the
//'    bulk term \eqn{(1-q)L-qR}. When its magnitude is within `bulk_tol` and
//'    both tails are at most \eqn{10^{-12}}, compare only the log tail sums.
//' 4. Process increasing probabilities, carrying the lower bound forward.
//'    Return the upper endpoint or the first atom in the final bracket.
//'
//' @section What must not change:
//' A plateau requires its left edge. Keep jumps and weight each normal
//' within its own bins before inversion.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-phase-ab-regressions.R`
//' * `tests/testthat/test-maths-prediction.R`
//' @noRd
int solve_selected_quantiles(const double* probs, int P, const double* mu, const double* sd,
                             const double* inv_sd, int n, const double* adj, int K,
                             const double* limits, const double* prefix,
                             const double* atom_x, const double* atom_w, int M,
                             double lo_init, double hi_init, double m_hint, double s_hint,
                             bool check_brackets, double* out,
                             const double* comp_mass_opt = nullptr,
                             const std::vector<int>* exact_idx_opt = nullptr,
                             const std::vector<double>* log_adj_sparse_opt = nullptr) {
  std::vector<unsigned char> bin_active(K, 0u);
  std::vector<unsigned char> exact_comp(n, 0u);
  for (int b = 0; b < K; ++b) {
    const double* adj_b = adj + static_cast<std::size_t>(b) * n;
    for (int i = 0; i < n; ++i) {
      const double w = adj_b[i];
      if (w != 0.0) {
        bin_active[b] = 1u;
        if (w > 1.0 || !std::isfinite(w)) exact_comp[i] = 1u;
      }
    }
  }
  const bool has_log_adj = (exact_idx_opt != nullptr && log_adj_sparse_opt != nullptr &&
                            static_cast<int>(exact_idx_opt->size()) == n);
  if (has_log_adj) {
    for (int i = 0; i < n; ++i) {
      if ((*exact_idx_opt)[i] >= 0) exact_comp[i] = 1u;
    }
  }
  double tot_atoms = 0.0;
  bool has_atom_at_lo = false;
  for (int a = 0; a < M; ++a) {
    tot_atoms += atom_w[a];
    if (atom_x[a] == lo_init) has_atom_at_lo = true;
  }
  const double tot_all = prefix[K] + tot_atoms;
  const double plateau_eps = 16.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, tot_all);
  const double bulk_tol = 64.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, tot_all);
  const double round_bound =
      std::max(64.0, 16.0 * std::sqrt(static_cast<double>(std::max(1, n)))) *
      std::numeric_limits<double>::epsilon();

  auto get_log_w = [&](int b, int i) -> double {
    if (has_log_adj) {
      const int eidx = (*exact_idx_opt)[i];
      if (eidx >= 0) return (*log_adj_sparse_opt)[static_cast<std::size_t>(eidx) * K + b];
    }
    const double w = adj[static_cast<std::size_t>(b) * n + i];
    return (w > 0.0) ? std::log(w) : -std::numeric_limits<double>::infinity();
  };

  // Lazily cached lower-endpoint normal tails for visited finite-lower active bins.
  std::vector<unsigned char> bin_lo_ready(K, 0u);
  std::vector<std::vector<double>> bin_lo_tail(K);
  std::vector<std::vector<unsigned char>> bin_lo_neg(K);
  auto ensure_bin_lo = [&](int bin) {
    if (bin_lo_ready[bin] || !std::isfinite(limits[bin])) return;
    bin_lo_tail[bin].resize(n);
    bin_lo_neg[bin].resize(n);
    const double lim_lo = limits[bin];
    double* lt = bin_lo_tail[bin].data();
    unsigned char* ln = bin_lo_neg[bin].data();
    for (int i = 0; i < n; ++i) {
      const double lo_z = (lim_lo - mu[i]) * inv_sd[i];
      if (lo_z <= -10.0) {
        ln[i] = 1u;
        lt[i] = 0.0;
      } else if (lo_z >= 10.0) {
        ln[i] = 0u;
        lt[i] = 0.0;
      } else if (lo_z < 0.0) {
        ln[i] = 1u;
        lt[i] = 0.5 * std::erfc(-lo_z * kInvSqrt2);
      } else {
        ln[i] = 0u;
        lt[i] = 0.5 * std::erfc(lo_z * kInvSqrt2);
      }
    }
    bin_lo_ready[bin] = 1u;
  };

  bool exact_ready = false;
  bool uniform_mass = false;
  std::vector<double> bin_mass;
  std::vector<double> comp_tot;
  std::vector<double> bin_tot_exact;
  auto ensure_exact = [&]() {
    if (exact_ready) return;
    bin_mass.assign(static_cast<std::size_t>(K) * n, 0.0);
    comp_tot.assign(n, 0.0);
    bin_tot_exact.assign(K, 0.0);
    for (int b = 0; b < K; ++b) {
      if (!bin_active[b]) continue;
      const double* adj_b = adj + static_cast<std::size_t>(b) * n;
      double bt = 0.0, bt_c = 0.0;
      for (int i = 0; i < n; ++i) {
        const double isd = inv_sd[i];
        const double lo_z = std::isfinite(limits[b]) ? (limits[b] - mu[i]) * isd : -std::numeric_limits<double>::infinity();
        const double hi_z = std::isfinite(limits[b + 1]) ? (limits[b + 1] - mu[i]) * isd : std::numeric_limits<double>::infinity();
        double bm = 0.0;
        if (exact_comp[i]) {
          const double lw = get_log_w(b, i);
          if (std::isfinite(lw)) {
            const double lp = log_norm_interval(lo_z, hi_z);
            if (std::isfinite(lp)) bm = std::exp(lw + lp);
          }
        } else {
          const double w = adj_b[i];
          if (w == 0.0) continue;
          bm = w * norm_interval_prob_exact(lo_z, hi_z);
        }
        bin_mass[static_cast<std::size_t>(b) * n + i] = bm;
        comp_tot[i] += bm;
        neumaier_add(bt, bt_c, bm);
      }
      bin_tot_exact[b] = bt + bt_c;
    }
    if (comp_mass_opt != nullptr) {
      for (int i = 0; i < n; ++i) comp_tot[i] = comp_mass_opt[i];
    }
    if (n + M > 0) {
      const double ref_m = (n > 0) ? comp_tot[0] : atom_w[0];
      bool same = (ref_m > 0.0);
      for (int i = 0; i < n && same; ++i) {
        if (comp_tot[i] != ref_m) same = false;
      }
      for (int a = 0; a < M && same; ++a) {
        if (atom_w[a] != ref_m) same = false;
      }
      uniform_mass = same;
    }
    exact_ready = true;
  };

  std::vector<double> log_r_buf, log_l_buf;
  auto eval_residual = [&](double x, double q, double& err_out, double& df_out,
                           bool& ge_out, bool& exact_tie_out) {
    exact_tie_out = false;
    int bin = 0;
    while (bin + 1 < K && limits[bin + 1] <= x) ++bin;
    double pts_le_s = 0.0, pts_le_c = 0.0;
    double pts_gt_s = 0.0, pts_gt_c = 0.0;
    int n_pts_le = 0;
    for (int a = 0; a < M; ++a) {
      if (atom_x[a] <= x) {
        neumaier_add(pts_le_s, pts_le_c, atom_w[a]);
        ++n_pts_le;
      } else {
        neumaier_add(pts_gt_s, pts_gt_c, atom_w[a]);
      }
    }
    const double pts_le = pts_le_s + pts_le_c;
    const double pts_gt = pts_gt_s + pts_gt_c;
    if (!bin_active[bin]) {
      exact_tie_out = true;
      double f_left = pts_le + prefix[bin];
      double s_right = pts_gt + std::max(0.0, prefix[K] - prefix[bin + 1]);
      err_out = (1.0 - q) * f_left - q * s_right;
      if (std::abs(err_out) <= 4.0 * plateau_eps) {
        ensure_exact();
        double fl_s = pts_le_s, fl_c = pts_le_c;
        double sr_s = pts_gt_s, sr_c = pts_gt_c;
        for (int b = 0; b < bin; ++b) neumaier_add(fl_s, fl_c, bin_tot_exact[b]);
        for (int b = bin + 1; b < K; ++b) neumaier_add(sr_s, sr_c, bin_tot_exact[b]);
        f_left = fl_s + fl_c;
        s_right = sr_s + sr_c;
        err_out = (1.0 - q) * f_left - q * s_right;
      }
      df_out = 0.0;
      ge_out = (err_out >= -plateau_eps);
      return;
    }

    const double lim_lo = limits[bin];
    const double lim_hi = limits[bin + 1];
    const double* adj_b = adj + static_cast<std::size_t>(bin) * n;
    double f_bin = 0.0;
    double pdf = 0.0;
    const double log_inv_sqrt2pi = std::log(kInvSqrt2Pi);
    if (!std::isfinite(lim_lo)) {
      for (int i = 0; i < n; ++i) {
        if (exact_comp[i]) {
          const double lw = get_log_w(bin, i);
          if (!std::isfinite(lw)) continue;
          const double isd = inv_sd[i];
          const double h = (x - mu[i]) * isd;
          const double lp = log_norm_interval(-std::numeric_limits<double>::infinity(), h);
          if (std::isfinite(lp)) f_bin += std::exp(lw + lp);
          const double lpdf = lw - 0.5 * h * h + log_inv_sqrt2pi + std::log(isd);
          if (lpdf > -700.0) pdf += std::exp(lpdf);
          continue;
        }
        const double w = adj_b[i];
        if (w == 0.0) continue;
        const double isd = inv_sd[i];
        const double h = (x - mu[i]) * isd;
        if (h >= 10.0) {
          f_bin += w;
        } else if (h > -10.0) {
          const double prob = (h >= 0.0)
              ? (1.0 - 0.5 * std::erfc(h * kInvSqrt2))
              : (0.5 * std::erfc(-h * kInvSqrt2));
          f_bin += w * prob;
          pdf += w * kInvSqrt2Pi * std::exp(-0.5 * h * h) * isd;
        }
      }
    } else {
      ensure_bin_lo(bin);
      const double* lt = bin_lo_tail[bin].data();
      const unsigned char* ln = bin_lo_neg[bin].data();
      for (int i = 0; i < n; ++i) {
        if (exact_comp[i]) {
          const double lw = get_log_w(bin, i);
          if (!std::isfinite(lw)) continue;
          const double isd = inv_sd[i];
          const double h = (x - mu[i]) * isd;
          const double lo_z = (lim_lo - mu[i]) * isd;
          const double lp = log_norm_interval(lo_z, h);
          if (std::isfinite(lp)) f_bin += std::exp(lw + lp);
          const double lpdf = lw - 0.5 * h * h + log_inv_sqrt2pi + std::log(isd);
          if (lpdf > -700.0) pdf += std::exp(lpdf);
          continue;
        }
        const double w = adj_b[i];
        if (w == 0.0) continue;
        const double isd = inv_sd[i];
        const double h = (x - mu[i]) * isd;
        if (!ln[i]) {
          const double lti = lt[i];
          if (lti == 0.0) continue;
          if (h >= 10.0) {
            f_bin += w * lti;
          } else {
            f_bin += w * std::max(0.0, lti - 0.5 * std::erfc(h * kInvSqrt2));
            pdf += w * kInvSqrt2Pi * std::exp(-0.5 * h * h) * isd;
          }
        } else if (h <= -10.0) {
          continue;
        } else if (h <= 0.0) {
          f_bin += w * std::max(0.0, 0.5 * std::erfc(-h * kInvSqrt2) - lt[i]);
          pdf += w * kInvSqrt2Pi * std::exp(-0.5 * h * h) * isd;
        } else if (h < 10.0) {
          f_bin += w * std::max(0.0, 1.0 - lt[i] - 0.5 * std::erfc(h * kInvSqrt2));
          pdf += w * kInvSqrt2Pi * std::exp(-0.5 * h * h) * isd;
        } else {
          f_bin += w * (1.0 - lt[i]);
        }
      }
    }

    const double fast_err = pts_le + prefix[bin] + f_bin - q;
    const double x_scale = std::max(1.0, std::abs(x));
    const bool need_exact =
        std::abs(fast_err) <= std::max(1e-10, 8.0 * round_bound) &&
        (pdf <= 1e-4 || round_bound >= 1e-8 * pdf * x_scale);
    if (!need_exact) {
      err_out = fast_err;
      df_out = pdf;
      ge_out = (fast_err >= 0.0);
      return;
    }

    ensure_exact();
    double left_s = pts_le_s, left_c = pts_le_c;
    double right_s = pts_gt_s, right_c = pts_gt_c;
    int n_comp_le = 0;
    double sum_f_right = 0.0;
    double sum_s_left = 0.0;
    for (int i = 0; i < n; ++i) {
      const double isd = inv_sd[i];
      const double h = (x - mu[i]) * isd;
      if (mu[i] <= x) {
        ++n_comp_le;
        neumaier_add(left_s, left_c, comp_tot[i]);
        double si = 0.0;
        if (exact_comp[i]) {
          const double lw = get_log_w(bin, i);
          if (std::isfinite(lw)) {
            const double hi_z = std::isfinite(lim_hi) ? (lim_hi - mu[i]) * isd : std::numeric_limits<double>::infinity();
            const double lp = log_norm_interval(h, hi_z);
            if (std::isfinite(lp)) si += std::exp(lw + lp);
          }
        } else {
          const double w = adj_b[i];
          if (w > 0.0) {
            const double hi_z = std::isfinite(lim_hi) ? (lim_hi - mu[i]) * isd : std::numeric_limits<double>::infinity();
            si += w * norm_interval_prob_exact(h, hi_z);
          }
        }
        for (int b = bin + 1; b < K; ++b) si += bin_mass[static_cast<std::size_t>(b) * n + i];
        sum_s_left += si;
      } else {
        neumaier_add(right_s, right_c, comp_tot[i]);
        double fi = 0.0;
        for (int b = 0; b < bin; ++b) fi += bin_mass[static_cast<std::size_t>(b) * n + i];
        if (exact_comp[i]) {
          const double lw = get_log_w(bin, i);
          if (std::isfinite(lw)) {
            const double lo_z = std::isfinite(lim_lo) ? (lim_lo - mu[i]) * isd : -std::numeric_limits<double>::infinity();
            const double lp = log_norm_interval(lo_z, h);
            if (std::isfinite(lp)) fi += std::exp(lw + lp);
          }
        } else {
          const double w = adj_b[i];
          if (w > 0.0) {
            const double lo_z = std::isfinite(lim_lo) ? (lim_lo - mu[i]) * isd : -std::numeric_limits<double>::infinity();
            fi += w * norm_interval_prob_exact(lo_z, h);
          }
        }
        sum_f_right += fi;
      }
    }
    const double left_tot = left_s + left_c;
    const double right_tot = right_s + right_c;
    const bool exact_uniform_tie =
        uniform_mass && (n + M > 0) &&
        (static_cast<double>(n_pts_le + n_comp_le) / static_cast<double>(n + M) == q);
    const double bulk_diff = exact_uniform_tie ? 0.0 : ((1.0 - q) * left_tot - q * right_tot);
    err_out = bulk_diff + (sum_f_right - sum_s_left);
    df_out = pdf;
    const double max_tail = std::max(sum_f_right, sum_s_left);
    if (std::abs(bulk_diff) <= bulk_tol && max_tail <= 1e-12) {
      exact_tie_out = true;
      log_r_buf.clear();
      log_l_buf.clear();
      for (int i = 0; i < n; ++i) {
        const double isd = inv_sd[i];
        const double h = (x - mu[i]) * isd;
        if (mu[i] <= x) {
          for (int b = bin; b < K; ++b) {
            const double lw = get_log_w(b, i);
            if (!std::isfinite(lw)) continue;
            const double lo_z = (b == bin) ? h : (std::isfinite(limits[b]) ? (limits[b] - mu[i]) * isd : -std::numeric_limits<double>::infinity());
            const double hi_z = std::isfinite(limits[b + 1]) ? (limits[b + 1] - mu[i]) * isd : std::numeric_limits<double>::infinity();
            const double lp = log_norm_interval(lo_z, hi_z);
            if (std::isfinite(lp)) log_l_buf.push_back(lw + lp);
          }
        } else {
          for (int b = 0; b <= bin; ++b) {
            const double lw = get_log_w(b, i);
            if (!std::isfinite(lw)) continue;
            const double lo_z = std::isfinite(limits[b]) ? (limits[b] - mu[i]) * isd : -std::numeric_limits<double>::infinity();
            const double hi_z = (b == bin) ? h : (std::isfinite(limits[b + 1]) ? (limits[b + 1] - mu[i]) * isd : std::numeric_limits<double>::infinity());
            const double lp = log_norm_interval(lo_z, hi_z);
            if (std::isfinite(lp)) log_r_buf.push_back(lw + lp);
          }
        }
      }
      ge_out = (vec_lse(log_r_buf) >= vec_lse(log_l_buf));
    } else {
      ge_out = (err_out >= 0.0);
    }
  };

  if (P == 0) return 0;

  std::vector<int> ord(P);
  for (int p = 0; p < P; ++p) ord[p] = p;
  std::sort(ord.begin(), ord.end(), [&](int a, int b) { return probs[a] < probs[b]; });

  // Evaluate cdf(lo_init) ONCE (and cdf(hi_init) ONCE if checking brackets).
  if (check_brackets) {
    if (!std::isfinite(lo_init) || !std::isfinite(hi_init)) return 2;
    double err_hi = 0.0, df_hi = 0.0;
    bool ge_hi = false, tie_hi = false;
    eval_residual(hi_init, probs[ord.back()], err_hi, df_hi, ge_hi, tie_hi);
    if (!ge_hi) return 2;
  }
  double err_lo0 = 0.0, df_lo0 = 0.0;
  bool ge_lo0 = false, tie_lo0 = false;
  eval_residual(lo_init, probs[ord.front()], err_lo0, df_lo0, ge_lo0, tie_lo0);
  if (check_brackets && ge_lo0 && !has_atom_at_lo) return 3;
  const double cdf_lo_val = err_lo0 + probs[ord.front()];

  double running_lower = lo_init;
  for (int idx = 0; idx < P; ++idx) {
    const int p = ord[idx];
    const double q = probs[p];
    if (cdf_lo_val >= q || (idx == 0 && ge_lo0)) {
      // Double-check exact residual at lo_init only if near boundary
      double err_lo = 0.0, df_lo = 0.0;
      bool ge_lo = false, tie_lo = false;
      if (idx == 0) {
        ge_lo = ge_lo0;
      } else {
        eval_residual(lo_init, q, err_lo, df_lo, ge_lo, tie_lo);
      }
      if (ge_lo) {
        out[p] = lo_init;
        continue;
      }
    }
    double lower = running_lower;
    double upper = hi_init;
    double x = 0.5 * (lower + upper);
    if (std::isfinite(m_hint) && std::isfinite(s_hint) && s_hint > 0.0 && q > 0.0 && q < 1.0) {
      const double guess = m_hint + Rf_qnorm5(q, 0.0, 1.0, 1, 0) * s_hint;
      if (guess > lower && guess < upper) x = guess;
    }
    double prev_abs_err = std::numeric_limits<double>::infinity();
    double last_bisect_width = upper - lower;
    int since_bisect = 0;
    int n_forced_bisect = 0;
    double root = upper;
    for (int iter = 0; iter < 150; ++iter) {
      double err = 0.0, df = 0.0;
      bool ge = false, exact_tie = false;
      eval_residual(x, q, err, df, ge, exact_tie);
      const double abs_err = std::abs(err);
      if (!ge) lower = x; else upper = x;
      const double width = upper - lower;
      const double x_tol = 1e-11 * std::max(1.0, std::abs(x));
      if (width <= x_tol) {
        root = upper;
        break;
      }
      if (width <= 0.5 * last_bisect_width) {
        last_bisect_width = width;
        since_bisect = 0;
      }
      const int newton_limit = (n_forced_bisect == 0) ? 8 : 2;
      double x_next = 0.5 * (lower + upper);
      bool used_newton = false;
      if (!exact_tie && df > 1e-18 && std::isfinite(err / df)) {
        const double delta = err / df;
        const double cand = x - delta;
        if (df > 1e-8 && std::abs(delta) <= 0.25 * x_tol && since_bisect < newton_limit) {
          const double nudge = ge ? (cand - 0.5 * x_tol) : (cand + 0.5 * x_tol);
          if (nudge > lower && nudge < upper) {
            x_next = nudge;
            used_newton = true;
          }
        } else if (cand > lower && cand < upper &&
                   (iter < 2 || abs_err < 0.5 * prev_abs_err) &&
                   since_bisect < newton_limit) {
          x_next = cand;
          used_newton = true;
        }
      }
      if (used_newton) {
        ++since_bisect;
      } else {
        ++n_forced_bisect;
        since_bisect = 0;
        last_bisect_width = width;
      }
      if (x_next == lower || x_next == upper) {
        root = upper;
        break;
      }
      prev_abs_err = abs_err;
      x = x_next;
      root = upper;
    }
    if (M > 0) {
      double best_atom = std::numeric_limits<double>::infinity();
      for (int a = 0; a < M; ++a) {
        if (atom_x[a] >= lower && atom_x[a] <= upper && atom_x[a] < best_atom) {
          best_atom = atom_x[a];
        }
      }
      if (std::isfinite(best_atom)) root = best_atom;
    }
    out[p] = root;
    if (lower > running_lower) running_lower = lower;
  }
  return 0;
}

}  // namespace

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The precomputed selected quantiles
//'
//' Uses externally supplied bin integrals and search limits.
//'
//' @section Model and estimand of the precomputed selected quantiles:
//' For a normalized mixture of interval-weighted normals and atoms,
//' return the generalized inverse at each requested probability.
//'
//' @section Derivation:
//' Pass `adjusted` as the coefficients of the Gaussian densities within
//' bins and `prefix` as their cumulative mass at each lower edge to
//' `solve_selected_quantiles()`. The mean and SD of equally weighted
//' unselected normals supply only a starting guess.
//'
//' @section What must not change:
//' The caller supplies a valid bracket and separate atom masses.
//' This entry point disables the chart bracket checks.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-phase-ab-regressions.R`
//' @noRd
extern "C" SEXP rm_selected_mixture_quantiles(SEXP probs_s, SEXP mu_s, SEXP sd_s,
                                              SEXP adjusted_s, SEXP limits_s,
                                              SEXP prefix_s, SEXP atom_x_s,
                                              SEXP atom_w_s, SEXP lo_s, SEXP hi_s) {
  if (TYPEOF(probs_s) != REALSXP || TYPEOF(mu_s) != REALSXP || TYPEOF(sd_s) != REALSXP ||
      TYPEOF(adjusted_s) != REALSXP || !Rf_isMatrix(adjusted_s) ||
      TYPEOF(limits_s) != REALSXP || TYPEOF(prefix_s) != REALSXP ||
      TYPEOF(atom_x_s) != REALSXP || TYPEOF(atom_w_s) != REALSXP ||
      TYPEOF(lo_s) != REALSXP || TYPEOF(hi_s) != REALSXP) {
    Rf_error("Invalid arguments to rm_selected_mixture_quantiles.");
  }
  const int P = Rf_length(probs_s);
  const int n = Rf_length(mu_s);
  const int K = Rf_ncols(adjusted_s);
  const int M = Rf_length(atom_x_s);
  if (K < 1 || Rf_length(sd_s) != n || Rf_nrows(adjusted_s) != n ||
      Rf_length(limits_s) != K + 1 || Rf_length(prefix_s) != K + 1 ||
      Rf_length(atom_w_s) != M || Rf_length(lo_s) != 1 || Rf_length(hi_s) != 1) {
    Rf_error("Dimension mismatch in rm_selected_mixture_quantiles.");
  }
  const double* probs = REAL(probs_s);
  const double* mu = REAL(mu_s);
  const double* sd = REAL(sd_s);
  const double* adj = REAL(adjusted_s);
  const double* limits = REAL(limits_s);
  const double* prefix = REAL(prefix_s);
  const double* atom_x = REAL(atom_x_s);
  const double* atom_w = REAL(atom_w_s);
  const double lo_init = REAL(lo_s)[0];
  const double hi_init = REAL(hi_s)[0];

  std::vector<double> inv_sd(n);
  double m_hint = 0.0, v_hint = 0.0;
  for (int i = 0; i < n; ++i) {
    inv_sd[i] = 1.0 / sd[i];
    m_hint += mu[i];
  }
  if (n > 0) {
    m_hint /= static_cast<double>(n);
    for (int i = 0; i < n; ++i) {
      const double d = mu[i] - m_hint;
      v_hint += sd[i] * sd[i] + d * d;
    }
    v_hint = std::sqrt(v_hint / static_cast<double>(n));
  }

  SEXP out_s = PROTECT(Rf_allocVector(REALSXP, P));
  solve_selected_quantiles(probs, P, mu, sd, inv_sd.data(), n, adj, K, limits, prefix,
                           atom_x, atom_w, M, lo_init, hi_init, m_hint, v_hint,
                           false, REAL(out_s));
  UNPROTECT(1);
  return out_s;
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The predictive chart quantiles
//'
//' Builds the bin integrals and search limits for `solve_selected_quantiles()`.
//'
//' @section Model and estimand of the predictive chart quantiles:
//' For `.chart_quantile()` choose a component with mass \eqn{p_i}. Within
//' it weight \eqn{N(\mu_i,s_i^2)} by `omega` on increasing bins. Return
//' quantiles of the resulting mixture including the supplied atoms.
//'
//' @section Derivation:
//' 1. For normal CDF \eqn{H_i} compute `bm_row` and `norm_i` as
//' \deqn{P_{ij}=H_i(b_{j+1})-H_i(b_j),\qquad A_i=\sum_j\omega_{ij}P_{ij}.}
//' 2. Set `adj` to \eqn{p_i\omega_{ij}/A_i}. Sum \eqn{\mathrm{adj}_{ij}P_{ij}}
//'    into `bin_tot` and then `prefix`. Use compensated sums and, for tiny
//'    normalizers, `log_norm_interval()` and log weights.
//' 3. Extend the range of \eqn{\mu_i\pm12s_i} to include all atoms.
//'    `solve_selected_quantiles()` checks the upper endpoint but skips the
//'    lower check at an atom, so it can return that atom for a quantile
//'    strictly below it.
//'
//' @section What must not change:
//' Each component retains its original probability. A jump at the lower
//' endpoint \eqn{l} crosses the target when \eqn{F(l^-)<q\le F(l)}.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-phase-ab-regressions.R`
//' * `tests/testthat/test-maths-prediction.R`
//' @noRd
extern "C" SEXP rm_selected_chart_quantiles(SEXP probs_s, SEXP mu_s, SEXP sd_s,
                                            SEXP mass_s, SEXP omega_s, SEXP limits_s,
                                            SEXP atom_x_s, SEXP atom_w_s) {
  if (TYPEOF(probs_s) != REALSXP || TYPEOF(mu_s) != REALSXP || TYPEOF(sd_s) != REALSXP ||
      TYPEOF(mass_s) != REALSXP || TYPEOF(omega_s) != REALSXP || !Rf_isMatrix(omega_s) ||
      TYPEOF(limits_s) != REALSXP || TYPEOF(atom_x_s) != REALSXP || TYPEOF(atom_w_s) != REALSXP) {
    Rf_error("Invalid arguments to rm_selected_chart_quantiles.");
  }
  const int P = Rf_length(probs_s);
  const int n = Rf_length(mu_s);
  const int K = Rf_ncols(omega_s);
  const int M = Rf_length(atom_x_s);
  if (K < 1 || Rf_length(sd_s) != n || Rf_length(mass_s) != n || Rf_nrows(omega_s) != n ||
      Rf_length(limits_s) != K + 1 || Rf_length(atom_w_s) != M) {
    Rf_error("Dimension mismatch in rm_selected_chart_quantiles.");
  }
  const double* probs = REAL(probs_s);
  const double* mu = REAL(mu_s);
  const double* sd = REAL(sd_s);
  const double* mass = REAL(mass_s);
  const double* omega = REAL(omega_s);
  const double* limits = REAL(limits_s);
  const double* atom_x = REAL(atom_x_s);
  const double* atom_w = REAL(atom_w_s);

  auto make_res = [&](int status, SEXP vals) -> SEXP {
    SEXP res = PROTECT(Rf_allocVector(VECSXP, 2));
    SEXP nms = PROTECT(Rf_allocVector(STRSXP, 2));
    SET_STRING_ELT(nms, 0, Rf_mkChar("status"));
    SET_STRING_ELT(nms, 1, Rf_mkChar("values"));
    Rf_setAttrib(res, R_NamesSymbol, nms);
    SET_VECTOR_ELT(res, 0, Rf_ScalarInteger(status));
    SET_VECTOR_ELT(res, 1, vals);
    UNPROTECT(2);
    return res;
  };

  std::vector<double> inv_sd(n);
  std::vector<double> adj(static_cast<std::size_t>(K) * n, 0.0);
  std::vector<int> exact_idx(n, -1);
  std::vector<double> log_adj_sparse;
  std::vector<double> bin_tot(K, 0.0);
  std::vector<double> bin_tot_c(K, 0.0);
  std::vector<double> bm_row(K);
  std::vector<double> lp_row(K);
  std::vector<double> lterms;
  double lo_init = std::numeric_limits<double>::infinity();
  double hi_init = -std::numeric_limits<double>::infinity();
  double m_sum = 0.0, w_sum = 0.0;

  for (int i = 0; i < n; ++i) {
    const double mu_i = mu[i];
    const double sd_i = sd[i];
    const double isd = 1.0 / sd_i;
    inv_sd[i] = isd;
    const double lo_i = mu_i - 12.0 * sd_i;
    const double hi_i = mu_i + 12.0 * sd_i;
    if (lo_i < lo_init) lo_init = lo_i;
    if (hi_i > hi_init) hi_init = hi_i;
    const double mi = mass[i];
    m_sum += mi * mu_i;
    w_sum += mi;

    double norm_i = 0.0;
    for (int b = 0; b < K; ++b) {
      const double wb = omega[static_cast<std::size_t>(b) * n + i];
      if (wb == 0.0) {
        bm_row[b] = 0.0;
        continue;
      }
      const double lo_z = std::isfinite(limits[b]) ? (limits[b] - mu_i) * isd : -std::numeric_limits<double>::infinity();
      const double hi_z = std::isfinite(limits[b + 1]) ? (limits[b + 1] - mu_i) * isd : std::numeric_limits<double>::infinity();
      const double pm = norm_interval_prob_fast(lo_z, hi_z);
      bm_row[b] = pm;
      norm_i += wb * pm;
    }
    if (norm_i > 1e-15 && std::isfinite(norm_i)) {
      const double scale_i = mi / norm_i;
      for (int b = 0; b < K; ++b) {
        const double wb = omega[static_cast<std::size_t>(b) * n + i];
        if (wb == 0.0) continue;
        const double ab = wb * scale_i;
        adj[static_cast<std::size_t>(b) * n + i] = ab;
        neumaier_add(bin_tot[b], bin_tot_c[b], ab * bm_row[b]);
      }
    } else {
      // Extreme selected tail: compute normalization and adjusted weights in exact log space
      // so conditional mass is preserved even when the unconditional tail underflows double.
      lterms.clear();
      for (int b = 0; b < K; ++b) {
        const double wb = omega[static_cast<std::size_t>(b) * n + i];
        lp_row[b] = -std::numeric_limits<double>::infinity();
        if (!(wb > 0.0) || !std::isfinite(wb)) continue;
        const double lo_z = std::isfinite(limits[b]) ? (limits[b] - mu_i) * isd : -std::numeric_limits<double>::infinity();
        const double hi_z = std::isfinite(limits[b + 1]) ? (limits[b + 1] - mu_i) * isd : std::numeric_limits<double>::infinity();
        const double lp = log_norm_interval(lo_z, hi_z);
        lp_row[b] = lp;
        if (std::isfinite(lp)) lterms.push_back(std::log(wb) + lp);
      }
      const double log_norm = vec_lse(lterms);
      if (!std::isfinite(log_norm)) {
        return make_res(1, R_NilValue);
      }
      const int eidx = static_cast<int>(log_adj_sparse.size()) / K;
      exact_idx[i] = eidx;
      log_adj_sparse.resize(static_cast<std::size_t>(eidx + 1) * K, -std::numeric_limits<double>::infinity());
      const double log_mi = (mi > 0.0) ? std::log(mi) : -std::numeric_limits<double>::infinity();
      for (int b = 0; b < K; ++b) {
        const double wb = omega[static_cast<std::size_t>(b) * n + i];
        if (!(wb > 0.0) || !std::isfinite(wb) || !std::isfinite(log_mi)) continue;
        const double la = std::log(wb) + log_mi - log_norm;
        log_adj_sparse[static_cast<std::size_t>(eidx) * K + b] = la;
        adj[static_cast<std::size_t>(b) * n + i] = (la > 700.0) ? std::numeric_limits<double>::infinity() : std::exp(la);
        if (std::isfinite(lp_row[b])) {
          neumaier_add(bin_tot[b], bin_tot_c[b], std::exp(la + lp_row[b]));
        }
      }
    }
  }
  for (int a = 0; a < M; ++a) {
    if (atom_x[a] < lo_init) lo_init = atom_x[a];
    if (atom_x[a] > hi_init) hi_init = atom_x[a];
    m_sum += atom_w[a] * atom_x[a];
    w_sum += atom_w[a];
  }
  std::vector<double> prefix(K + 1, 0.0);
  for (int b = 0; b < K; ++b) prefix[b + 1] = prefix[b] + (bin_tot[b] + bin_tot_c[b]);

  double m_hint = (w_sum > 0.0) ? (m_sum / w_sum) : 0.0;
  double v_sum = 0.0;
  for (int i = 0; i < n; ++i) {
    const double d = mu[i] - m_hint;
    v_sum += mass[i] * (sd[i] * sd[i] + d * d);
  }
  for (int a = 0; a < M; ++a) {
    const double d = atom_x[a] - m_hint;
    v_sum += atom_w[a] * d * d;
  }
  const double s_hint = (w_sum > 0.0 && v_sum > 0.0) ? std::sqrt(v_sum / w_sum) : 1.0;

  SEXP out_s = PROTECT(Rf_allocVector(REALSXP, P));
  const int st = solve_selected_quantiles(
      probs, P, mu, sd, inv_sd.data(), n, adj.data(), K, limits, prefix.data(),
      atom_x, atom_w, M, lo_init, hi_init, m_hint, s_hint, true, REAL(out_s),
      mass, log_adj_sparse.empty() ? nullptr : &exact_idx,
      log_adj_sparse.empty() ? nullptr : &log_adj_sparse);
  SEXP res = make_res(st, st == 0 ? out_s : R_NilValue);
  UNPROTECT(1);
  return res;
}

// ---------------------------------------------------------------------------
// 8. rm_z_slices: fast z-curve density grid average across studies per draw
// ---------------------------------------------------------------------------
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The row-averaged z ordinates
//'
//' Evaluates densities at all requested grid points within each posterior draw.
//'
//' @section Model and estimand of the row-averaged z ordinates:
//' For each draw in `.z_slices()` average row densities or extrapolated
//' intensities on the z scale. Let \eqn{m_i,s_i} be the supplied normal
//' parameters, \eqn{a_i} the inverse normalizer `inv` and \eqn{w_i(z)}
//' the supplied grid weight for eligible studies, one otherwise.
//'
//' @section Derivation:
//' Standardizing the grid point contributes \eqn{1/s_i}. Store the constant
//' \eqn{a_i/(N s_i\sqrt{2\pi})} in `coeff` and sum
//' \deqn{N^{-1}\sum_{i=1}^N a_i w_i(z)\phi((z-m_i)/s_i)/s_i.}
//'
//' @section What must not change:
//' The input parameters are already in z units. Preserve the requested
//' cutoff side and keep the posterior draws separate.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-phase-ab-regressions.R`
//' * `tests/testthat/test-zplot.R`
//' @noRd
extern "C" SEXP rm_z_slices(SEXP grid_s, SEXP mu_s, SEXP sd_s, SEXP inv_s,
                            SEXP w_grid_s, SEXP studies_s) {
  if (TYPEOF(grid_s) != REALSXP || TYPEOF(mu_s) != REALSXP || !Rf_isMatrix(mu_s) ||
      TYPEOF(sd_s) != REALSXP || !Rf_isMatrix(sd_s) ||
      TYPEOF(inv_s) != REALSXP || !Rf_isMatrix(inv_s)) {
    Rf_error("Invalid arguments to rm_z_slices.");
  }
  const int m = Rf_nrows(mu_s);
  const int N = Rf_ncols(mu_s);
  const int G = Rf_length(grid_s);
  if (Rf_nrows(sd_s) != m || Rf_ncols(sd_s) != N ||
      Rf_nrows(inv_s) != m || Rf_ncols(inv_s) != N) {
    Rf_error("Dimension mismatch in rm_z_slices.");
  }
  const bool has_w = (w_grid_s != R_NilValue && studies_s != R_NilValue && Rf_length(studies_s) > 0);
  const double* w_grid = nullptr;
  std::vector<unsigned char> is_sel;
  if (has_w) {
    if (TYPEOF(w_grid_s) != REALSXP || !Rf_isMatrix(w_grid_s) ||
        Rf_nrows(w_grid_s) != m || Rf_ncols(w_grid_s) != G ||
        TYPEOF(studies_s) != INTSXP) {
      Rf_error("Invalid selection weight arguments to rm_z_slices.");
    }
    w_grid = REAL(w_grid_s);
    is_sel.assign(N, 0u);
    const int* st = INTEGER(studies_s);
    const int ns = Rf_length(studies_s);
    for (int s = 0; s < ns; ++s) {
      if (st[s] < 1 || st[s] > N) Rf_error("Study index out of bounds in rm_z_slices.");
      is_sel[st[s] - 1] = 1u;
    }
  }

  const double* grid = REAL(grid_s);
  const double* mu = REAL(mu_s);
  const double* sd = REAL(sd_s);
  const double* inv = REAL(inv_s);
  const double inv_N = 1.0 / static_cast<double>(N);

  SEXP out_s = PROTECT(Rf_allocMatrix(REALSXP, m, G));
  double* out = REAL(out_s);
  std::fill(out, out + static_cast<std::size_t>(m) * G, 0.0);

  std::vector<double> inv_sd(static_cast<std::size_t>(m) * N);
  std::vector<double> coeff(static_cast<std::size_t>(m) * N);
  for (std::size_t idx = 0; idx < static_cast<std::size_t>(m) * N; ++idx) {
    const double isd = 1.0 / sd[idx];
    inv_sd[idx] = isd;
    coeff[idx] = kInvSqrt2Pi * isd * inv[idx] * inv_N;
  }

  for (int j = 0; j < G; ++j) {
    const double gj = grid[j];
    double* out_j = out + static_cast<std::size_t>(j) * m;
    const double* wj = has_w ? (w_grid + static_cast<std::size_t>(j) * m) : nullptr;
    for (int s = 0; s < N; ++s) {
      const std::size_t col_off = static_cast<std::size_t>(s) * m;
      const double* mu_s_col = mu + col_off;
      const double* isd_col = inv_sd.data() + col_off;
      const double* c_col = coeff.data() + col_off;
      if (has_w && is_sel[s]) {
        for (int i = 0; i < m; ++i) {
          const double z = (gj - mu_s_col[i]) * isd_col[i];
          out_j[i] += c_col[i] * wj[i] * std::exp(-0.5 * z * z);
        }
      } else {
        for (int i = 0; i < m; ++i) {
          const double z = (gj - mu_s_col[i]) * isd_col[i];
          out_j[i] += c_col[i] * std::exp(-0.5 * z * z);
        }
      }
    }
  }

  UNPROTECT(1);
  return out_s;
}

// Block-diagonal Gaussian normal equations for conditional marginal ordinates:
// For each draw i and each block b in part, factor M_b = V_b + G_b(i) = L L^T,
// solve L w_theta = theta_b, L w_resid = resid_b, and accumulate
// precision[i] += ||w_theta||^2, gradient[i] += w_theta . w_resid.
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The likelihood terms of a Gaussian coordinate
//'
//' Supplies the normal equations for location changes in `.ordinate_plan()`.
//'
//' @section Model and estimand of the likelihood terms of a Gaussian coordinate:
//' At a retained draw change a scalar coordinate by \eqn{h}, shifting
//' the observation mean by \eqn{h\theta} with covariance \eqn{M} fixed.
//' Return the likelihood precision and gradient for this coordinate.
//'
//' @section Derivation:
//' 1. In the log likelihood ratio the determinant and normal constant cancel.
//'    With `resid` \eqn{r} and \eqn{Q=M^{-1}}, expansion gives
//' \deqn{-\tfrac12[(r-h\theta)^\top Q(r-h\theta)-r^\top Qr]=h\theta^\top Qr-\tfrac12 h^2\theta^\top Q\theta.}
//' 2. For each block solve with the lower covariance factor `L` for
//'    `w_th` and `w_res`. Add the squared norm of the first to `prec_out`
//'    and their dot product to `grad_out`. A singleton divides products by
//'    its variance. With no random kernels reuse the sampling factor.
//' 3. The shortcut requires positive singleton variances and successful
//'    block Cholesky factors but omits the prescribed reciprocal condition
//'    check. `.ordinate_plan()` reports factorization failure as singularity.
//'
//' @section What must not change:
//' The caller adds prior terms. A coordinate that changes covariance or
//' selection normalization does not have this quadratic alone.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-phase-ab-regressions.R`
//' @noRd
extern "C" SEXP rm_mv_gaussian_normal_eq(SEXP theta_s, SEXP resid_s, SEXP V_s,
                                         SEXP kernels_s, SEXP weights_s,
                                         SEXP tau_s, SEXP owner_s, SEXP part_s) {
  if (TYPEOF(theta_s) != REALSXP || !Rf_isMatrix(theta_s) ||
      TYPEOF(resid_s) != REALSXP || !Rf_isMatrix(resid_s)) {
    Rf_error("Invalid theta or residual matrix in rm_mv_gaussian_normal_eq.");
  }
  const int n = Rf_nrows(theta_s);
  const int N = Rf_ncols(theta_s);
  if (Rf_nrows(resid_s) != n || Rf_ncols(resid_s) != N) {
    Rf_error("Mismatched theta and residual dimensions in rm_mv_gaussian_normal_eq.");
  }
  const double* theta = REAL(theta_s);
  const double* resid = REAL(resid_s);

  SEXP out_s = PROTECT(Rf_allocMatrix(REALSXP, n, 2));
  double* prec_out = REAL(out_s);
  double* grad_out = prec_out + n;
  if (n == 0 || N == 0) {
    std::fill(prec_out, prec_out + static_cast<std::size_t>(2) * n, 0.0);
    UNPROTECT(1);
    return out_s;
  }
  std::fill(prec_out, prec_out + static_cast<std::size_t>(2) * n, 0.0);

  MvInputs mv = parse_mv_inputs(n, N, V_s, kernels_s, weights_s, tau_s, owner_s);
  std::vector<BlockSlice> blocks = slice_blocks(mv, part_s);

  int max_k = 1;
  for (const auto& sl : blocks) {
    if (sl.k > max_k) max_k = sl.k;
  }
  std::vector<double> M(static_cast<std::size_t>(max_k) * max_k);
  std::vector<double> L(static_cast<std::size_t>(max_k) * max_k);
  std::vector<double> tau_buf(max_k);
  std::vector<double> w_th(max_k);
  std::vector<double> w_res(max_k);

  for (const auto& sl : blocks) {
    const int k = sl.k;
    if (mv.J == 0) {
      // Sampling covariance only: factor V_b once across all draws.
      if (k == 1) {
        const double v = sl.Vb[0];
        if (!std::isfinite(v) || v <= 0.0) {
          UNPROTECT(1);
          return make_err_list("chol", 1, v);
        }
        const double inv_v = 1.0 / v;
        const int g0 = sl.rows[0];
        const double* th_col = theta + static_cast<std::size_t>(g0) * n;
        const double* rs_col = resid + static_cast<std::size_t>(g0) * n;
        for (int i = 0; i < n; ++i) {
          const double ti = th_col[i];
          prec_out[i] += ti * ti * inv_v;
          grad_out[i] += ti * rs_col[i] * inv_v;
        }
      } else {
        if (!chol_lower(sl.Vb.data(), L.data(), k)) {
          UNPROTECT(1);
          return make_err_list("chol", 1, 0.0);
        }
        for (int i = 0; i < n; ++i) {
          for (int r = 0; r < k; ++r) {
            const int gr = sl.rows[r];
            double st = theta[i + static_cast<std::size_t>(gr) * n];
            double sr = resid[i + static_cast<std::size_t>(gr) * n];
            const double* Lr = L.data() + static_cast<std::size_t>(r) * k;
            for (int c = 0; c < r; ++c) {
              const double lrc = Lr[c];
              st -= lrc * w_th[c];
              sr -= lrc * w_res[c];
            }
            const double inv_d = 1.0 / Lr[r];
            const double wt = st * inv_d;
            const double wr = sr * inv_d;
            w_th[r] = wt;
            w_res[r] = wr;
            prec_out[i] += wt * wt;
            grad_out[i] += wt * wr;
          }
        }
      }
      continue;
    }

    if (k == 1) {
      const int g0 = sl.rows[0];
      const double* th_col = theta + static_cast<std::size_t>(g0) * n;
      const double* rs_col = resid + static_cast<std::size_t>(g0) * n;
      for (int i = 0; i < n; ++i) {
        assemble_block_cov(mv, sl, i, true, M.data(), tau_buf.data());
        const double v = M[0];
        if (!std::isfinite(v) || v <= 0.0) {
          UNPROTECT(1);
          return make_err_list("chol", i + 1, v);
        }
        const double inv_v = 1.0 / v;
        const double ti = th_col[i];
        prec_out[i] += ti * ti * inv_v;
        grad_out[i] += ti * rs_col[i] * inv_v;
      }
    } else {
      for (int i = 0; i < n; ++i) {
        assemble_block_cov(mv, sl, i, true, M.data(), tau_buf.data());
        if (!chol_lower(M.data(), L.data(), k)) {
          UNPROTECT(1);
          return make_err_list("chol", i + 1, 0.0);
        }
        for (int r = 0; r < k; ++r) {
          const int gr = sl.rows[r];
          double st = theta[i + static_cast<std::size_t>(gr) * n];
          double sr = resid[i + static_cast<std::size_t>(gr) * n];
          const double* Lr = L.data() + static_cast<std::size_t>(r) * k;
          for (int c = 0; c < r; ++c) {
            const double lrc = Lr[c];
            st -= lrc * w_th[c];
            sr -= lrc * w_res[c];
          }
          const double inv_d = 1.0 / Lr[r];
          const double wt = st * inv_d;
          const double wr = sr * inv_d;
          w_th[r] = wt;
          w_res[r] = wr;
          prec_out[i] += wt * wt;
          grad_out[i] += wt * wr;
        }
      }
    }
  }

  UNPROTECT(1);
  return out_s;
}

namespace {

// See `rng_sel_intervals()` for the model and derivation.
inline double rng_log_interval_mass(double lo, double hi) {
  if (!(lo < hi)) return R_NegInf;
  const bool rev = (lo > 0.0);
  const double big = Rf_pnorm5(rev ? -lo : hi, 0.0, 1.0, 1, 1);
  const double sml = Rf_pnorm5(rev ? -hi : lo, 0.0, 1.0, 1, 1);
  if (!std::isfinite(big)) return R_NegInf;
  if (!std::isfinite(sml)) return big;
  const double d = sml - big;
  if (d >= 0.0) return R_NegInf;
  return big + std::log(-std::expm1(d));
}

// See `log_norm_interval()` for the model and derivation.
inline double rng_log_total(const double* x, int n) {
  double mx = R_NegInf;
  for (int i = 0; i < n; ++i) if (x[i] > mx) mx = x[i];
  if (!std::isfinite(mx)) return R_NegInf;
  double s = 0.0;
  for (int i = 0; i < n; ++i) s += std::exp(x[i] - mx);
  return mx + std::log(s);
}

// See `rng_sel_intervals()` for the model and derivation.
inline int rng_sample_log_index(const double* lm, int n) {
  if (n == 1) return 0;
  double mx = R_NegInf;
  for (int i = 0; i < n; ++i) if (lm[i] > mx) mx = lm[i];
  double tot = 0.0;
  for (int i = 0; i < n; ++i) tot += std::exp(lm[i] - mx);
  const double target = unif_rand() * tot;
  double acc = 0.0;
  for (int i = 0; i < n - 1; ++i) {
    acc += std::exp(lm[i] - mx);
    if (target <= acc) return i;
  }
  return n - 1;
}

// See `rng_sel_intervals()` for the model and derivation.
inline bool rng_trunc_norm(double lo, double hi, double& z_out) {
  const bool right = (lo > 0.0);
  const double left = Rf_pnorm5(right ? -hi : lo, 0.0, 1.0, 1, 1);
  const double top  = Rf_pnorm5(right ? -lo : hi, 0.0, 1.0, 1, 1);
  const double u = unif_rand();
  const double lp = top + std::log(u + (1.0 - u) * std::exp(left - top));
  const double z = Rf_qnorm5(lp, 0.0, 1.0, 1, 1);
  if (!std::isfinite(z)) return false;
  z_out = right ? -z : z;
  return true;
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The selected row innovation
//'
//' Splits one conditional Gaussian draw into a bin choice and a truncated innovation.
//'
//' @section Model and estimand of the selected row innovation:
//' Conditional on shared factors let \eqn{Y=m+sU}, \eqn{U\sim N(0,1)}
//' before selection. Under bin weights `w` on \eqn{dY/\mathrm{se}},
//' \eqn{d=\pm1}, return the signed innovation intervals, log bin masses
//' and log total for sampling.
//'
//' @section Derivation:
//' 1. In `smu` use \eqn{dm}. Descending cuts become
//'    \eqn{a_j=(c_j\mathrm{se}-dm)/s} for \eqn{dU}. The absolute Jacobian
//'    \eqn{s} cancels the normal density scale.
//' 2. `rng_log_interval_mass()` reflects right tails and subtracts as in
//'    `log_norm_interval()`. Sum `mass_out` on the log scale:
//' \deqn{M_j=w_j[\Phi(a_j)-\Phi(a_{j+1})],\qquad \mathrm{tot\_out}=\log\sum_j M_j.}
//' 3. `rng_sample_sel_innov()` uses `rng_sample_log_index()` to draw a bin
//'    proportional to \eqn{M_j} by cumulative sums after removing the
//'    maximum log weight. For \eqn{v\sim U(0,1)}, `rng_trunc_norm()` inverts
//'    \eqn{(1-v)\Phi(a_{j+1})+v\Phi(a_j)} in log space, reflecting right
//'    tails first. Undo the reflection and multiply by `sign` to recover `U`.
//'
//' @section What must not change:
//' A zero weight excludes the bin. Keep the original sampling SE when the
//' conditional SD differs.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-selected-joint-rng.R`
//' * `tests/testthat/test-phase-ab-regressions.R`
//' @noRd
inline bool rng_sel_intervals(double mu, double sd, double se, const double* z_cuts,
                              int B, double sign, const double* w,
                              double* lo_out, double* hi_out, double* mass_out, double& tot_out) {
  const double inv_sd = 1.0 / sd;
  const double smu = sign * mu;
  double prev_cut = (z_cuts[0] * se - smu) * inv_sd;
  double mx = R_NegInf;
  for (int j = 0; j < B; ++j) {
    const double next_cut = (z_cuts[j + 1] * se - smu) * inv_sd;
    hi_out[j] = prev_cut;
    lo_out[j] = next_cut;
    prev_cut = next_cut;
    const double mj = (w[j] > 0.0) ? (std::log(w[j]) + rng_log_interval_mass(lo_out[j], hi_out[j])) : R_NegInf;
    if (std::isnan(mj)) return false;
    mass_out[j] = mj;
    if (mj > mx) mx = mj;
  }
  if (!std::isfinite(mx)) return false;
  double s = 0.0;
  for (int j = 0; j < B; ++j) s += std::exp(mass_out[j] - mx);
  tot_out = mx + std::log(s);
  return std::isfinite(tot_out);
}

// See `rng_sel_intervals()` for the model and derivation.
inline bool rng_sample_sel_innov(const double* lo, const double* hi, const double* mass,
                                 int B, double sign, double& out) {
  const int j = rng_sample_log_index(mass, B);
  double z = 0.0;
  if (!rng_trunc_norm(lo[j], hi[j], z)) return false;
  out = sign * z;
  return true;
}

// Exact upper bound on log P_i(Y_i) when sign * mean_i lies in [small_i, large_i].
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The rejection bound for a Gaussian row
//'
//' Bounds one factor in the rejection samplers for joint publication events.
//'
//' @section Model and estimand of the rejection bound for a Gaussian row:
//' For signed mean \eqn{m\in[l,h]} and fixed SD `sd` bound the log
//' expectation of the bin weights scaled to \eqn{[0,1]}.
//'
//' @section Derivation:
//' 1. Subtract `baseline` \eqn{b=\min_j w_j} using total probability one.
//'    If \eqn{P_j(m)} is the normal mass in bin \eqn{j}, then
//' \deqn{A(m)\le\min\left(1,b+\sum_j(w_j-b)\sup_{t\in[l,h]}P_j(t)\right).}
//' 2. For endpoints \eqn{a,c}, the derivative is
//'    \eqn{[\phi((a-t)/s)-\phi((c-t)/s)]/s}. A finite bin peaks at
//'    its midpoint clipped to the mean range. Half-lines use the favorable
//'    endpoint with limiting probability one at infinity. Sum in log space.
//'
//' @section What must not change:
//' Different bins can peak at different means. Use the sum only as an envelope.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-selected-joint-rng.R`
//' * `tests/testthat/test-phase-ab-regressions.R`
//' @noRd
inline double rng_item_box_bound(double small_v, double large_v, double sd, double se,
                                 const double* z_cuts, int B, const double* w, double baseline) {
  double top = (baseline > 0.0) ? std::log(baseline) : R_NegInf;
  const double inv_sd = 1.0 / sd;
  for (int j = 0; j < B; ++j) {
    if (!(w[j] > baseline)) continue;
    const double lo = se * z_cuts[j + 1];
    const double hi = se * z_cuts[j];
    const double mid = 0.5 * (lo + hi);
    double mode = std::min(large_v, std::max(small_v, mid));
    double val = 0.0;
    if (std::isfinite(mode)) {
      val = rng_log_interval_mass((lo - mode) * inv_sd, (hi - mode) * inv_sd);
    }
    val += std::log(w[j] - baseline);
    const double pk = std::max(top, val);
    if (std::isfinite(pk)) {
      top = pk + std::log(std::exp(top - pk) + std::exp(val - pk));
    }
  }
  return std::min(top, 0.0);
}

// See `rng_sample_r1()` for the model and derivation.
inline bool rng_detect_r1(const double* M, int k, std::vector<double>& loading,
                          std::vector<double>& resid) {
  if (k < 3) return false;
  std::vector<double> sd(k);
  for (int i = 0; i < k; ++i) {
    const double d = M[i * k + i];
    if (!std::isfinite(d) || d <= 0.0) return false;
    sd[i] = std::sqrt(d);
  }
  double best_abs = 0.0;
  int pi = -1, pj = -1;
  for (int i = 0; i < k; ++i) {
    for (int j = 0; j < i; ++j) {
      const double cij = M[i * k + j] / (sd[i] * sd[j]);
      if (!std::isfinite(cij)) return false;
      if (std::abs(cij) > best_abs) {
        best_abs = std::abs(cij);
        pi = i;
        pj = j;
      }
    }
  }
  if (pi < 0 || best_abs == 0.0) return false;
  double best_h = -1.0;
  int ph = -1;
  for (int h = 0; h < k; ++h) {
    if (h == pi || h == pj) continue;
    const double cih = std::abs(M[pi * k + h] / (sd[pi] * sd[h]));
    const double cjh = std::abs(M[pj * k + h] / (sd[pj] * sd[h]));
    const double mn = std::min(cih, cjh);
    if (mn > best_h) { best_h = mn; ph = h; }
  }
  if (ph < 0) return false;
  const double c_ij = M[pi * k + pj] / (sd[pi] * sd[pj]);
  const double c_ih = M[pi * k + ph] / (sd[pi] * sd[ph]);
  const double c_jh = M[pj * k + ph] / (sd[pj] * sd[ph]);
  if (c_jh == 0.0) return false;
  const double tol = 64.0 * std::numeric_limits<double>::epsilon();
  const double v = c_ij * (c_ih / c_jh);
  if (!std::isfinite(v) || v <= 0.0 || v >= 1.0 - tol) return false;
  const double sv = std::sqrt(v);
  std::vector<double> u(k);
  for (int i = 0; i < k; ++i) {
    u[i] = (i == pi) ? sv : (M[pi * k + i] / (sd[pi] * sd[i])) / sv;
    if (!std::isfinite(u[i]) || std::abs(u[i]) >= 1.0 - tol) return false;
  }
  for (int i = 0; i < k; ++i) {
    for (int j = 0; j < i; ++j) {
      const double cij = M[i * k + j] / (sd[i] * sd[j]);
      if (std::abs(u[i] * u[j] - cij) > tol * std::max(1.0, std::abs(cij))) return false;
    }
  }
  loading.resize(k);
  resid.resize(k);
  for (int i = 0; i < k; ++i) {
    loading[i] = u[i] * sd[i];
    resid[i] = sd[i] * std::sqrt(1.0 - u[i] * u[i]);
  }
  return true;
}

struct RngNestedPlan {
  std::vector<double> unit;
  double common = 0.0;
  double parent = 0.0;
  std::vector<double> extra;
  std::vector<double> sd;
  std::vector<int> owner;
  std::vector<std::vector<int>> groups;
};

// See `rng_sample_nested()` for the model and derivation.
inline bool rng_detect_nested_unit(const double* M, const double* unit, int k, RngNestedPlan& plan) {
  std::vector<double> C(static_cast<std::size_t>(k) * k);
  double common = std::numeric_limits<double>::infinity();
  for (int i = 0; i < k; ++i) {
    if (!std::isfinite(unit[i]) || unit[i] <= 0.0) return false;
    for (int j = 0; j < k; ++j) {
      const double v = M[i * k + j] / (unit[i] * unit[j]);
      if (!std::isfinite(v)) return false;
      C[i * k + j] = v;
      if (i != j && v < common) common = v;
    }
  }
  if (!std::isfinite(common) || common < 0.0) return false;
  const double eps = 64.0 * std::numeric_limits<double>::epsilon();
  auto close = [&](double a, double b) {
    return std::abs(a - b) <= eps * std::max(std::abs(a), std::abs(b));
  };
  plan.groups.clear();
  plan.owner.assign(k, -1);
  std::vector<double> extra_v;
  for (int i = 0; i < k; ++i) {
    if (plan.owner[i] >= 0) continue;
    const int id = static_cast<int>(plan.groups.size());
    plan.groups.emplace_back(1, i);
    plan.owner[i] = id;
    double level = common;
    for (int j = i + 1; j < k; ++j) {
      if (!close(C[i * k + j], common)) {
        if (plan.owner[j] >= 0) return false;
        level = C[i * k + j];
        plan.groups.back().push_back(j);
        plan.owner[j] = id;
      }
    }
    if (!(level >= common)) return false;
    extra_v.push_back(level - common);
  }
  const int G = static_cast<int>(plan.groups.size());
  if (G <= 1 || G >= k) return false;
  for (int i = 0; i < k; ++i) {
    for (int j = 0; j < i; ++j) {
      const double pred = common + (plan.owner[i] == plan.owner[j] ? extra_v[plan.owner[i]] : 0.0);
      if (!close(pred, C[i * k + j])) return false;
    }
  }
  plan.unit.assign(unit, unit + k);
  plan.common = common;
  plan.parent = std::sqrt(common);
  plan.extra.resize(G);
  for (int g = 0; g < G; ++g) plan.extra[g] = std::sqrt(extra_v[g]);
  plan.sd.resize(k);
  for (int i = 0; i < k; ++i) {
    const double v = C[i * k + i] - common - extra_v[plan.owner[i]];
    if (!std::isfinite(v) || v <= 0.0) return false;
    plan.sd[i] = std::sqrt(v);
  }
  return true;
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The one-factor publication draw
//'
//' Draws the common factor before completing individual observations.
//'
//' @section Model and estimand of the one-factor publication draw:
//' Let \eqn{Y_i=\mu_i+l_iZ+s_iU_i} for independent standard normals.
//' Return a joint draw tilted by the product of active row weights.
//'
//' @section Derivation:
//' 1. `rng_detect_r1()` uses correlations \eqn{C_{ij}=u_i u_j} off diagonal.
//'    Recover \eqn{u_i^2=C_{ij}C_{ih}/C_{jh}}, infer other signed loadings,
//'    and verify all pairs. Multiply \eqn{u_i,\sqrt{1-u_i^2}} by marginal
//'    SDs to get `loading` and `resid`.
//' 2. Integrating out independent rows gives factor density proportional to
//'    \eqn{\phi(z)\prod_i A_i(z)}, with `tot_i` the log expectation of the
//'    weight at mean \eqn{\mu_i+l_i z}. Constant factors cancel.
//' 3. On cell \eqn{C} bound the product by \eqn{B_C} via `rng_item_box_bound()`.
//'    Sample a cell proportional to \eqn{B_C P(Z\in C)}, then a truncated
//'    standard normal in it. The proposal is proportional to \eqn{B_C\phi(z)}.
//'    Accept with probability \eqn{\prod_{i\in\mathrm{varying}}A_i(z)/B_C}
//'    using `dens` minus `bound`. Split rejected cells and update areas.
//' 4. Given the accepted `z` draw independent tilted innovations as in
//'    `rng_sel_intervals()` and ordinary normals for exempt rows.
//'
//' @section What must not change:
//' Exempt rows still share the accepted factor. Budget exhaustion returns
//' failure.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-selected-joint-rng.R`
//' * `tests/testthat/test-phase-ab-regressions.R`
//' @noRd
inline bool rng_sample_r1(const double* mu, const double* loading, const double* resid,
                          const double* se, int k, const double* z_cuts, int B,
                          double sign, const double* w, const int* active,
                          int budget, double* y_out) {
  double baseline = w[0];
  for (int j = 1; j < B; ++j) if (w[j] < baseline) baseline = w[j];
  std::vector<int> varying;
  varying.reserve(k);
  for (int i = 0; i < k; ++i) if (active[i] && loading[i] != 0.0) varying.push_back(i);
  const int nv = static_cast<int>(varying.size());

  std::vector<double> lo_buf(static_cast<std::size_t>(k) * B);
  std::vector<double> hi_buf(static_cast<std::size_t>(k) * B);
  std::vector<double> mass_buf(static_cast<std::size_t>(k) * B);

  double z = 0.0;
  if (nv == 0) {
    z = norm_rand();
  } else {
    auto env_cell = [&](double L, double R) -> double {
      double s = 0.0;
      for (int vi : varying) {
        const double c = sign * mu[vi];
        const double ld = sign * loading[vi];
        const double a = c + ld * L;
        const double b_v = c + ld * R;
        s += rng_item_box_bound(std::min(a, b_v), std::max(a, b_v), resid[vi], se[vi], z_cuts, B, w, baseline);
      }
      return s;
    };
    std::vector<double> left = {R_NegInf, -6, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6};
    std::vector<double> right = {-6, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6, R_PosInf};
    const int nc0 = static_cast<int>(left.size());
    std::vector<double> bound(nc0), area(nc0);
    for (int c = 0; c < nc0; ++c) {
      bound[c] = env_cell(left[c], right[c]);
      area[c] = rng_log_interval_mass(left[c], right[c]) + bound[c];
    }
    bool accepted = false;
    for (int att = 0; att < budget; ++att) {
      const int nc = static_cast<int>(left.size());
      bool any_fin = false;
      for (int c = 0; c < nc; ++c) if (std::isfinite(area[c])) { any_fin = true; break; }
      if (!any_fin) return false;
      const int cell = rng_sample_log_index(area.data(), nc);
      if (!rng_trunc_norm(left[cell], right[cell], z)) return false;
      double dens = 0.0;
      for (int m = 0; m < nv; ++m) {
        const int vi = varying[m];
        double tot_i = 0.0;
        if (!rng_sel_intervals(mu[vi] + z * loading[vi], resid[vi], se[vi], z_cuts, B, sign, w,
                               lo_buf.data() + static_cast<std::size_t>(m) * B,
                               hi_buf.data() + static_cast<std::size_t>(m) * B,
                               mass_buf.data() + static_cast<std::size_t>(m) * B, tot_i)) {
          return false;
        }
        dens += tot_i;
      }
      if (dens > bound[cell] + 1e-10) return false;
      if (std::log(unif_rand()) < dens - bound[cell]) {
        accepted = true;
        break;
      }
      const double old_r = right[cell];
      right[cell] = z;
      bound[cell] = env_cell(left[cell], right[cell]);
      area[cell] = rng_log_interval_mass(left[cell], right[cell]) + bound[cell];
      left.push_back(z);
      right.push_back(old_r);
      const double b_new = env_cell(z, old_r);
      bound.push_back(b_new);
      area.push_back(rng_log_interval_mass(z, old_r) + b_new);
    }
    if (!accepted) return false;
  }

  std::vector<double> lo_tmp(B), hi_tmp(B), m_tmp(B);
  int v_pos = 0;
  for (int i = 0; i < k; ++i) {
    double innov = 0.0;
    if (!active[i]) {
      innov = norm_rand();
    } else if (loading[i] != 0.0) {
      if (!rng_sample_sel_innov(lo_buf.data() + static_cast<std::size_t>(v_pos) * B,
                                hi_buf.data() + static_cast<std::size_t>(v_pos) * B,
                                mass_buf.data() + static_cast<std::size_t>(v_pos) * B,
                                B, sign, innov)) return false;
      ++v_pos;
    } else {
      double tot_i = 0.0;
      if (!rng_sel_intervals(mu[i], resid[i], se[i], z_cuts, B, sign, w,
                             lo_tmp.data(), hi_tmp.data(), m_tmp.data(), tot_i)) return false;
      if (!rng_sample_sel_innov(lo_tmp.data(), hi_tmp.data(), m_tmp.data(), B, sign, innov)) return false;
    }
    y_out[i] = mu[i] + loading[i] * z + resid[i] * innov;
  }
  return true;
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The nested publication draw
//'
//' Samples the parent and child factors of a two-level Gaussian block.
//'
//' @section Model and estimand of the nested publication draw:
//' With independent standard normals and row units \eqn{u_i}, let
//' \eqn{Y_i=\mu_i+u_i(pZ_0+e_g Z_g+s_iU_i)} in group \eqn{g}. Draw from
//' this law tilted by the product of eligible publication weights.
//'
//' @section Derivation:
//' 1. `rng_detect_nested_unit()` divides covariance entries by \eqn{u_i u_j}.
//'    Off-diagonals equal `common` \eqn{p^2} plus \eqn{e_g^2} within group.
//'    Verify the partition and subtract both terms from the diagonal to
//'    obtain \eqn{s_i^2}. With zero common variance sample groups independently.
//' 2. Integrate row innovations as in `rng_sample_r1()`. Write \eqn{D(z)}
//'    for the product of direct factors given parent \eqn{z} and
//'    \eqn{H_g(z,t)} for each remaining group's product given child \eqn{t}.
//'    The target is proportional to
//' \deqn{\phi(z)D(z)\prod_g\phi(t_g)H_g(z,t_g).}
//' 3. Bound each child product by \eqn{B_g(z,t)} constant on child cells.
//'    Integrate this bound by summing normal cell probabilities times heights
//'    to get \eqn{T_g(z)}. Bound \eqn{D(z)\prod_g T_g(z)} by \eqn{B_0}
//'    on each parent cell using row bounds or favorable monotone endpoints.
//' 4. Draw the parent proportional to \eqn{\phi B_0} then children
//'    proportional to \eqn{\phi B_g/T_g}. Cancelling the proposal gives
//'    the acceptance probability whose log is `log_z0_ratio` plus `log_g_ratio`:
//' \deqn{\frac{D(z)\prod_g T_g(z)}{B_0(z)}\prod_g\frac{H_g(z,t_g)}{B_g(z,t_g)}.}
//' 5. Draw conditional rows after acceptance. A sole eligible row can enter
//'    `direct_sd` with variance \eqn{u_i^2(e_g^2+s_i^2)}. Given its observed
//'    deviation \eqn{r=(y_i-\mu_i)/u_i-pz}, normal regression restores
//'    \eqn{Z_g\mid r\sim N(e_g r/(e_g^2+s_i^2),s_i^2/(e_g^2+s_i^2))}
//'    for its exempt siblings.
//'
//' @section What must not change:
//' The two log ratios use the same uniform. Retain the shared child even
//' if only one row determines its publication weight.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-phase-ab-regressions.R`
//' * `tests/testthat/test-selected-joint-rng.R`
//' @noRd
inline bool rng_sample_nested(const double* mu, const RngNestedPlan& plan, const double* se,
                              int k, const double* z_cuts, int B, double sign, const double* w,
                              const int* active, int budget, double* y_out) {
  const int G = static_cast<int>(plan.groups.size());
  double baseline = w[0];
  bool mono_dec = true, mono_inc = true;
  for (int j = 1; j < B; ++j) {
    if (w[j] < baseline) baseline = w[j];
    if (w[j] > w[j - 1]) mono_dec = false;
    if (w[j] < w[j - 1]) mono_inc = false;
  }
  const bool monotone = mono_dec || mono_inc;
  const bool inc_in_z = (mono_dec && sign > 0.0) || (mono_inc && sign < 0.0);

  if (plan.common == 0.0) {
    for (int g = 0; g < G; ++g) {
      const auto& idx = plan.groups[g];
      const int mg = static_cast<int>(idx.size());
      std::vector<double> mu_g(mg), ld_g(mg), sd_g(mg), se_g(mg), y_g(mg);
      std::vector<int> act_g(mg);
      for (int m = 0; m < mg; ++m) {
        const int ii = idx[m];
        mu_g[m] = mu[ii];
        ld_g[m] = plan.unit[ii] * plan.extra[g];
        sd_g[m] = plan.unit[ii] * plan.sd[ii];
        se_g[m] = se[ii];
        act_g[m] = active[ii];
      }
      if (!rng_sample_r1(mu_g.data(), ld_g.data(), sd_g.data(), se_g.data(), mg,
                         z_cuts, B, sign, w, act_g.data(), budget, y_g.data())) return false;
      for (int m = 0; m < mg; ++m) y_out[idx[m]] = y_g[m];
    }
    return true;
  }

  std::vector<int> direct_idx;
  std::vector<double> direct_sd;
  std::vector<int> nested_g;
  std::vector<std::vector<int>> g_el;
  for (int g = 0; g < G; ++g) {
    std::vector<int> el;
    for (int ii : plan.groups[g]) if (active[ii]) el.push_back(ii);
    if (el.empty()) continue;
    if (plan.extra[g] == 0.0 || el.size() == 1) {
      for (int ii : el) {
        direct_idx.push_back(ii);
        direct_sd.push_back(plan.unit[ii] * std::sqrt(plan.extra[g] * plan.extra[g] + plan.sd[ii] * plan.sd[ii]));
      }
    } else {
      nested_g.push_back(g);
      g_el.push_back(std::move(el));
    }
  }

  if (nested_g.empty() && direct_idx.empty()) {
    const double z0 = norm_rand();
    for (int g = 0; g < G; ++g) {
      const double zg_draw = (plan.extra[g] > 0.0) ? norm_rand() : 0.0;
      for (int ii : plan.groups[g]) {
        y_out[ii] = mu[ii] + plan.unit[ii] * (plan.parent * z0 + plan.extra[g] * zg_draw + plan.sd[ii] * norm_rand());
      }
    }
    return true;
  }

  bool has_shared_extra = false;
  for (int g = 0; g < G; ++g) {
    if (plan.extra[g] > 0.0 && plan.groups[g].size() > 1) { has_shared_extra = true; break; }
  }
  if (nested_g.empty() && !has_shared_extra) {
    std::vector<double> ld0(k), sd_eff(k);
    for (int i = 0; i < k; ++i) {
      ld0[i] = plan.unit[i] * plan.parent;
      const double eg = plan.extra[plan.owner[i]];
      sd_eff[i] = plan.unit[i] * std::sqrt(eg * eg + plan.sd[i] * plan.sd[i]);
    }
    return rng_sample_r1(mu, ld0.data(), sd_eff.data(), se, k, z_cuts, B, sign, w, active, budget, y_out);
  }

  const int K = static_cast<int>(nested_g.size());
  const std::vector<double> init_l = {R_NegInf, -2.5, -1.0, 0.0, 1.0, 2.5};
  const std::vector<double> init_r = {-2.5, -1.0, 0.0, 1.0, 2.5, R_PosInf};
  std::vector<std::vector<double>> gl(K, init_l), gr(K, init_r), gm(K);
  for (int kk = 0; kk < K; ++kk) {
    gm[kk].resize(init_l.size());
    for (std::size_t c = 0; c < init_l.size(); ++c) gm[kk][c] = rng_log_interval_mass(init_l[c], init_r[c]);
  }

  auto eval_group_u_at = [&](int kk, double z0, std::vector<double>& u_out) {
    const auto& el = g_el[kk];
    const double eg = plan.extra[nested_g[kk]];
    const int nc = static_cast<int>(gl[kk].size());
    u_out.resize(nc);
    for (int c = 0; c < nc; ++c) {
      if (monotone) {
        const double ep = inc_in_z ? gr[kk][c] : gl[kk][c];
        if (!std::isfinite(ep)) { u_out[c] = 0.0; continue; }
        double s = 0.0;
        for (int ii : el) {
          const double pt = sign * (mu[ii] + plan.unit[ii] * (plan.parent * z0 + eg * ep));
          s += rng_item_box_bound(pt, pt, plan.unit[ii] * plan.sd[ii], se[ii], z_cuts, B, w, baseline);
        }
        u_out[c] = std::min(s, 0.0);
      } else {
        double s = 0.0;
        for (int ii : el) {
          const double base_v = sign * (mu[ii] + plan.unit[ii] * plan.parent * z0);
          const double ld1 = sign * plan.unit[ii] * eg;
          const double a = base_v + ld1 * gl[kk][c];
          const double bv = base_v + ld1 * gr[kk][c];
          s += rng_item_box_bound(std::min(a, bv), std::max(a, bv),
                                  plan.unit[ii] * plan.sd[ii], se[ii], z_cuts, B, w, baseline);
        }
        u_out[c] = std::min(s, 0.0);
      }
    }
  };

  std::vector<double> tmp_u, tmp_a;
  auto z0_env_cell = [&](double L0, double R0) -> double {
    double out = 0.0;
    for (std::size_t m = 0; m < direct_idx.size(); ++m) {
      const int ii = direct_idx[m];
      const double c = sign * mu[ii];
      const double ld0 = sign * plan.unit[ii] * plan.parent;
      const double a = c + ld0 * L0;
      const double bv = c + ld0 * R0;
      out += rng_item_box_bound(std::min(a, bv), std::max(a, bv), direct_sd[m], se[ii], z_cuts, B, w, baseline);
    }
    if (monotone) {
      const double ep0 = inc_in_z ? R0 : L0;
      if (std::isfinite(ep0)) {
        for (int kk = 0; kk < K; ++kk) {
          eval_group_u_at(kk, ep0, tmp_u);
          const int nc = static_cast<int>(tmp_u.size());
          tmp_a.resize(nc);
          for (int c = 0; c < nc; ++c) tmp_a[c] = gm[kk][c] + tmp_u[c];
          out += std::min(0.0, rng_log_total(tmp_a.data(), nc));
        }
      }
      return std::min(0.0, out);
    }
    for (int kk = 0; kk < K; ++kk) {
      const auto& el = g_el[kk];
      const double eg = plan.extra[nested_g[kk]];
      const int nc = static_cast<int>(gl[kk].size());
      tmp_a.resize(nc);
      for (int c = 0; c < nc; ++c) {
        double s = 0.0;
        for (int ii : el) {
          const double ld0 = sign * plan.unit[ii] * plan.parent;
          const double ld1 = sign * plan.unit[ii] * eg;
          const double s0 = std::min(ld0 * L0, ld0 * R0);
          const double l0 = std::max(ld0 * L0, ld0 * R0);
          const double s1 = std::min(ld1 * gl[kk][c], ld1 * gr[kk][c]);
          const double l1 = std::max(ld1 * gl[kk][c], ld1 * gr[kk][c]);
          s += rng_item_box_bound(sign * mu[ii] + s0 + s1, sign * mu[ii] + l0 + l1,
                                  plan.unit[ii] * plan.sd[ii], se[ii], z_cuts, B, w, baseline);
        }
        tmp_a[c] = gm[kk][c] + std::min(0.0, s);
      }
      out += std::min(0.0, rng_log_total(tmp_a.data(), nc));
    }
    return std::min(0.0, out);
  };

  std::vector<double> left = init_l, right = init_r;
  std::vector<double> bound(left.size()), area(left.size());
  for (std::size_t c = 0; c < left.size(); ++c) {
    bound[c] = z0_env_cell(left[c], right[c]);
    area[c] = rng_log_interval_mass(left[c], right[c]) + bound[c];
  }

  std::vector<std::vector<double>> u_list(K), a_list(K);
  std::vector<double> zg(K, 0.0), g_gaps(K, 0.0);
  std::vector<int> g_cells(K, 0);
  std::vector<double> dir_lo(direct_idx.size() * B), dir_hi(direct_idx.size() * B), dir_mass(direct_idx.size() * B);
  std::vector<std::vector<double>> nes_lo(K), nes_hi(K), nes_mass(K);
  for (int kk = 0; kk < K; ++kk) {
    const std::size_t sz = g_el[kk].size() * static_cast<std::size_t>(B);
    nes_lo[kk].resize(sz);
    nes_hi[kk].resize(sz);
    nes_mass[kk].resize(sz);
  }

  bool accepted = false;
  double z0 = 0.0;
  for (int att = 0; att < budget; ++att) {
    const int nc = static_cast<int>(left.size());
    bool any_fin = false;
    for (int c = 0; c < nc; ++c) if (std::isfinite(area[c])) { any_fin = true; break; }
    if (!any_fin) return false;
    const int cell = rng_sample_log_index(area.data(), nc);
    if (!rng_trunc_norm(left[cell], right[cell], z0)) return false;
    const double u_acc = std::log(unif_rand());

    double log_direct = 0.0;
    for (std::size_t m = 0; m < direct_idx.size(); ++m) {
      const int ii = direct_idx[m];
      double tot_i = 0.0;
      if (!rng_sel_intervals(mu[ii] + plan.unit[ii] * plan.parent * z0, direct_sd[m], se[ii],
                             z_cuts, B, sign, w,
                             dir_lo.data() + m * B, dir_hi.data() + m * B, dir_mass.data() + m * B, tot_i)) {
        return false;
      }
      log_direct += tot_i;
    }

    double sum_tp = 0.0;
    for (int kk = 0; kk < K; ++kk) {
      eval_group_u_at(kk, z0, u_list[kk]);
      const int nck = static_cast<int>(u_list[kk].size());
      a_list[kk].resize(nck);
      for (int c = 0; c < nck; ++c) a_list[kk][c] = gm[kk][c] + u_list[kk][c];
      sum_tp += rng_log_total(a_list[kk].data(), nck);
    }
    const double log_z0_ratio = log_direct + sum_tp - bound[cell];
    if (log_z0_ratio > 1e-10) return false;

    if (u_acc >= log_z0_ratio) {
      const double old_r = right[cell];
      right[cell] = z0;
      bound[cell] = z0_env_cell(left[cell], right[cell]);
      area[cell] = rng_log_interval_mass(left[cell], right[cell]) + bound[cell];
      left.push_back(z0);
      right.push_back(old_r);
      const double bn = z0_env_cell(z0, old_r);
      bound.push_back(bn);
      area.push_back(rng_log_interval_mass(z0, old_r) + bn);
      continue;
    }

    double log_g_ratio = 0.0;
    for (int kk = 0; kk < K; ++kk) {
      const int ck = rng_sample_log_index(a_list[kk].data(), static_cast<int>(a_list[kk].size()));
      g_cells[kk] = ck;
      double zk = 0.0;
      if (!rng_trunc_norm(gl[kk][ck], gr[kk][ck], zk)) return false;
      zg[kk] = zk;
      const auto& el = g_el[kk];
      const double eg = plan.extra[nested_g[kk]];
      double lh_k = 0.0;
      for (std::size_t m = 0; m < el.size(); ++m) {
        const int ii = el[m];
        double tot_i = 0.0;
        if (!rng_sel_intervals(mu[ii] + plan.unit[ii] * (plan.parent * z0 + eg * zk),
                               plan.unit[ii] * plan.sd[ii], se[ii], z_cuts, B, sign, w,
                               nes_lo[kk].data() + m * B, nes_hi[kk].data() + m * B,
                               nes_mass[kk].data() + m * B, tot_i)) {
          return false;
        }
        lh_k += tot_i;
      }
      const double gap_k = lh_k - u_list[kk][ck];
      if (gap_k > 1e-10) return false;
      g_gaps[kk] = gap_k;
      log_g_ratio += gap_k;
    }

    if (u_acc < log_z0_ratio + log_g_ratio) {
      accepted = true;
      break;
    }

    int worst_g = 0;
    for (int kk = 1; kk < K; ++kk) if (g_gaps[kk] < g_gaps[worst_g]) worst_g = kk;
    if (log_z0_ratio <= g_gaps[worst_g]) {
      const double old_r = right[cell];
      right[cell] = z0;
      bound[cell] = z0_env_cell(left[cell], right[cell]);
      area[cell] = rng_log_interval_mass(left[cell], right[cell]) + bound[cell];
      left.push_back(z0);
      right.push_back(old_r);
      const double bn = z0_env_cell(z0, old_r);
      bound.push_back(bn);
      area.push_back(rng_log_interval_mass(z0, old_r) + bn);
    } else {
      const int ck = g_cells[worst_g];
      const double zk = zg[worst_g];
      const double old_r = gr[worst_g][ck];
      gr[worst_g][ck] = zk;
      gm[worst_g][ck] = rng_log_interval_mass(gl[worst_g][ck], gr[worst_g][ck]);
      gl[worst_g].push_back(zk);
      gr[worst_g].push_back(old_r);
      gm[worst_g].push_back(rng_log_interval_mass(zk, old_r));
    }
  }
  if (!accepted) return false;

  for (int g = 0; g < G; ++g) {
    const auto& idx = plan.groups[g];
    int k_pos = -1;
    for (int kk = 0; kk < K; ++kk) if (nested_g[kk] == g) { k_pos = kk; break; }
    if (k_pos >= 0) {
      std::size_t m_el = 0;
      for (int ii : idx) {
        const double base_m = mu[ii] + plan.unit[ii] * (plan.parent * z0 + plan.extra[g] * zg[k_pos]);
        const double sd_i = plan.unit[ii] * plan.sd[ii];
        double innov = 0.0;
        if (active[ii]) {
          if (!rng_sample_sel_innov(nes_lo[k_pos].data() + m_el * B, nes_hi[k_pos].data() + m_el * B,
                                    nes_mass[k_pos].data() + m_el * B, B, sign, innov)) return false;
          ++m_el;
        } else {
          innov = norm_rand();
        }
        y_out[ii] = base_m + sd_i * innov;
      }
    } else {
      int n_act_g = 0, only_el = -1;
      for (int ii : idx) if (active[ii]) { ++n_act_g; only_el = ii; }
      if (n_act_g == 0) {
        const double z_g_draw = (plan.extra[g] > 0.0) ? norm_rand() : 0.0;
        for (int ii : idx) {
          y_out[ii] = mu[ii] + plan.unit[ii] * (plan.parent * z0 + plan.extra[g] * z_g_draw + plan.sd[ii] * norm_rand());
        }
      } else if (plan.extra[g] == 0.0) {
        for (int ii : idx) {
          const double base_m = mu[ii] + plan.unit[ii] * plan.parent * z0;
          const double sd_i = plan.unit[ii] * plan.sd[ii];
          double innov = 0.0;
          if (active[ii]) {
            std::size_t d_pos = 0;
            while (d_pos < direct_idx.size() && direct_idx[d_pos] != ii) ++d_pos;
            if (!rng_sample_sel_innov(dir_lo.data() + d_pos * B, dir_hi.data() + d_pos * B,
                                      dir_mass.data() + d_pos * B, B, sign, innov)) return false;
          } else {
            innov = norm_rand();
          }
          y_out[ii] = base_m + sd_i * innov;
        }
      } else {
        std::size_t d_pos = 0;
        while (d_pos < direct_idx.size() && direct_idx[d_pos] != only_el) ++d_pos;
        double innov = 0.0;
        if (!rng_sample_sel_innov(dir_lo.data() + d_pos * B, dir_hi.data() + d_pos * B,
                                  dir_mass.data() + d_pos * B, B, sign, innov)) return false;
        const double mu_el = mu[only_el] + plan.unit[only_el] * plan.parent * z0;
        const double y_el = mu_el + direct_sd[d_pos] * innov;
        y_out[only_el] = y_el;
        if (idx.size() > 1) {
          const double e2 = plan.extra[g] * plan.extra[g];
          const double v_el = plan.sd[only_el] * plan.sd[only_el];
          const double post_sd = std::sqrt(v_el / (e2 + v_el));
          const double post_mean = (plan.extra[g] / (e2 + v_el)) * ((y_el - mu_el) / plan.unit[only_el]);
          const double z_g_cond = post_mean + post_sd * norm_rand();
          for (int ii : idx) if (ii != only_el) {
            y_out[ii] = mu[ii] + plan.unit[ii] * (plan.parent * z0 + plan.extra[g] * z_g_cond + plan.sd[ii] * norm_rand());
          }
        }
      }
    }
  }
  return true;
}

}  // namespace

// Fast batched C++ publication RNG for independent, 1-factor, and 2-level nested
// product blocks. Unhandled rows (singular, dense non-nested, or budget errors)
// are flagged handled[i] = FALSE so R's .publication_product handles them identically.
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The product publication block
//'
//' Generates new joint responses for `.selected_joint_rng()`.
//'
//' @section Model and estimand of the product publication block:
//' For each supplied context in `.selected_joint_rng()` let \eqn{P=N(\mu,M)}
//' be the candidate law conditional on retained sources. Return a fresh
//' draw from \eqn{W(y)P(dy)/E_P W(Y)}, where \eqn{W} multiplies active
//' row weights, or signal an unhandled draw.
//'
//' @section Derivation:
//' 1. Slice the supplied covariance or assemble `M` from `fixed` and
//'    integrated kernels with their owning row scales on both axes as in
//'    `assemble_block_cov()`. `rows` indexes draws and `idx` indexes outcomes.
//' 2. For diagonal `M` the expectation factors. Draw each eligible row
//'    by `rng_sel_intervals()` and the rest with ordinary Gaussian noise.
//' 3. Otherwise try `rng_sample_r1()` for verified one-factor structure,
//'    then `rng_sample_nested()` for nested structure in SE or unit scales.
//'    Integrating their shared factors gives the full candidate covariance.
//'
//' @section What must not change:
//' Write `out` only for successful whole blocks. `handled` leaves other
//' draws to the R sampler. Best selection has a different event.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-phase-ab-regressions.R`
//' * `tests/testthat/test-selected-joint-rng.R`
//' @noRd
extern "C" SEXP rm_selected_joint_rng_block(SEXP mu_s, SEXP cov_list_s, SEXP rows_s,
                                            SEXP idx_s, SEXP se_s, SEXP z_cuts_s,
                                            SEXP sign_s, SEXP weights_s, SEXP active_s,
                                            SEXP budget_s) {
  if (TYPEOF(mu_s) != REALSXP || !Rf_isMatrix(mu_s) ||
      TYPEOF(cov_list_s) != VECSXP || TYPEOF(rows_s) != INTSXP ||
      TYPEOF(idx_s) != INTSXP || TYPEOF(se_s) != REALSXP ||
      TYPEOF(z_cuts_s) != REALSXP || TYPEOF(sign_s) != REALSXP ||
      TYPEOF(weights_s) != REALSXP || !Rf_isMatrix(weights_s) ||
      TYPEOF(active_s) != LGLSXP || TYPEOF(budget_s) != REALSXP) {
    Rf_error("Invalid arguments to rm_selected_joint_rng_block.");
  }
  const int n = Rf_nrows(mu_s);
  const int k = Rf_ncols(mu_s);
  const int B = Rf_ncols(weights_s);
  if (B < 1 || Rf_length(rows_s) != n || Rf_length(idx_s) != k || Rf_length(se_s) != k ||
      Rf_length(z_cuts_s) != B + 1 || Rf_nrows(weights_s) != n || Rf_length(active_s) != k ||
      Rf_length(sign_s) != 1 || Rf_length(budget_s) != 1) {
    Rf_error("Mismatched dimensions in rm_selected_joint_rng_block.");
  }
  const double* mu_mat = REAL(mu_s);
  const int* rows = INTEGER(rows_s);
  const int* idx = INTEGER(idx_s);
  const double* se = REAL(se_s);
  const double* z_cuts = REAL(z_cuts_s);
  const double sign = REAL(sign_s)[0];
  const double* w_mat = REAL(weights_s);
  const int* active = LOGICAL(active_s);
  const double budget_d = REAL(budget_s)[0];
  if (!std::isfinite(sign) || (sign != 1.0 && sign != -1.0) || !std::isfinite(budget_d)) {
    Rf_error("Invalid sign or budget in rm_selected_joint_rng_block.");
  }
  for (int r = 0; r < k; ++r) {
    if (idx[r] == NA_INTEGER || idx[r] < 1) Rf_error("Out-of-bounds index in rm_selected_joint_rng_block.");
  }
  const int budget = (budget_d > 1e7) ? 10000000 : std::max(1, static_cast<int>(budget_d));

  // Support either a compact selection_covariances list (kernels, weights, roots, index, fixed)
  // or a plain length-n_cov list of K x K covariance matrices.
  const bool is_sc = Rf_inherits(cov_list_s, "selection_covariances");
  int n_cov = 0;
  const double* sc_fixed = nullptr;
  int sc_K = 0;
  int sc_J = 0;
  int sc_n = 0;
  std::vector<const double*> sc_kernels;
  const double* sc_weights = nullptr;
  std::vector<const double*> sc_roots;
  std::vector<int> sc_index;
  std::vector<double> sc_fixed_b;
  std::vector<double> sc_ker_b;
  std::vector<double> sc_sd(k);

  if (is_sc) {
    auto get_field = [&](const char* nm) -> SEXP {
      SEXP nms = Rf_getAttrib(cov_list_s, R_NamesSymbol);
      if (TYPEOF(nms) != STRSXP) return R_NilValue;
      for (int j = 0; j < Rf_length(cov_list_s); ++j) {
        if (std::strcmp(CHAR(STRING_ELT(nms, j)), nm) == 0) return VECTOR_ELT(cov_list_s, j);
      }
      return R_NilValue;
    };
    SEXP fx_s = get_field("fixed");
    SEXP ks_s = get_field("kernels");
    SEXP ws_s = get_field("weights");
    SEXP rs_s = get_field("roots");
    SEXP ix_s = get_field("index");
    if (TYPEOF(fx_s) != REALSXP || !Rf_isMatrix(fx_s) ||
        TYPEOF(ks_s) != VECSXP || TYPEOF(ws_s) != REALSXP || !Rf_isMatrix(ws_s) ||
        TYPEOF(rs_s) != VECSXP || TYPEOF(ix_s) != INTSXP) {
      Rf_error("Invalid selection_covariances object in rm_selected_joint_rng_block.");
    }
    sc_K = Rf_nrows(fx_s);
    sc_fixed = REAL(fx_s);
    sc_J = Rf_length(ks_s);
    sc_n = Rf_nrows(ws_s);
    n_cov = sc_n;
    if (Rf_ncols(fx_s) != sc_K || Rf_ncols(ws_s) != sc_J || Rf_length(ix_s) != sc_J) {
      Rf_error("Mismatched selection_covariances dimensions in rm_selected_joint_rng_block.");
    }
    sc_weights = REAL(ws_s);
    sc_kernels.resize(sc_J);
    for (int j = 0; j < sc_J; ++j) {
      SEXP kj = VECTOR_ELT(ks_s, j);
      if (TYPEOF(kj) != REALSXP || !Rf_isMatrix(kj) || Rf_nrows(kj) != sc_K || Rf_ncols(kj) != sc_K) {
        Rf_error("Invalid kernel matrix in selection_covariances.");
      }
      sc_kernels[j] = REAL(kj);
    }
    const int n_r = Rf_length(rs_s);
    sc_roots.resize(n_r);
    for (int r = 0; r < n_r; ++r) {
      SEXP rr = VECTOR_ELT(rs_s, r);
      if (TYPEOF(rr) != REALSXP || !Rf_isMatrix(rr) || Rf_nrows(rr) != sc_n || Rf_ncols(rr) != sc_K) {
        Rf_error("Invalid root matrix in selection_covariances.");
      }
      sc_roots[r] = REAL(rr);
    }
    const int* ix_p = INTEGER(ix_s);
    sc_index.resize(sc_J);
    for (int j = 0; j < sc_J; ++j) {
      if (ix_p[j] < 1 || ix_p[j] > n_r) Rf_error("Root index out of bounds in selection_covariances.");
      sc_index[j] = ix_p[j] - 1;
    }
    // Pre-slice fixed and kernels for this k x k block once.
    for (int r = 0; r < k; ++r) {
      if (idx[r] > sc_K) Rf_error("Block index exceeds selection_covariances dimension.");
    }
    sc_fixed_b.resize(static_cast<std::size_t>(k) * k);
    for (int r = 0; r < k; ++r) {
      const int gr = idx[r] - 1;
      for (int c = 0; c < k; ++c) {
        const int gc = idx[c] - 1;
        sc_fixed_b[r * k + c] = sc_fixed[gr + static_cast<std::size_t>(gc) * sc_K];
      }
    }
    sc_ker_b.resize(static_cast<std::size_t>(sc_J) * k * k);
    for (int j = 0; j < sc_J; ++j) {
      double* dst = sc_ker_b.data() + static_cast<std::size_t>(j) * k * k;
      for (int r = 0; r < k; ++r) {
        const int gr = idx[r] - 1;
        for (int c = 0; c < k; ++c) {
          const int gc = idx[c] - 1;
          dst[r * k + c] = sc_kernels[j][gr + static_cast<std::size_t>(gc) * sc_K];
        }
      }
    }
  } else {
    n_cov = Rf_length(cov_list_s);
  }

  // Pre-extract plain covariance list pointers before acquiring R RNG state.
  std::vector<const double*> plain_covs;
  std::vector<int> plain_dim;
  if (!is_sc) {
    plain_covs.assign(static_cast<std::size_t>(n_cov), nullptr);
    plain_dim.assign(static_cast<std::size_t>(n_cov), 0);
    int max_idx = 0;
    for (int r = 0; r < k; ++r) if (idx[r] > max_idx) max_idx = idx[r];
    for (int d = 0; d < n; ++d) {
      if (rows[d] == NA_INTEGER) continue;
      const int r0 = rows[d] - 1;
      if (r0 < 0 || r0 >= n_cov) continue;
      if (plain_covs[r0] != nullptr) continue;
      SEXP full_cov_s = VECTOR_ELT(cov_list_s, r0);
      if (TYPEOF(full_cov_s) == REALSXP && Rf_isMatrix(full_cov_s) &&
          Rf_nrows(full_cov_s) >= max_idx && Rf_ncols(full_cov_s) >= max_idx) {
        plain_covs[r0] = REAL(full_cov_s);
        plain_dim[r0] = Rf_nrows(full_cov_s);
      }
    }
  }

  SEXP out_mat_s = PROTECT(Rf_allocMatrix(REALSXP, n, k));
  SEXP handled_s = PROTECT(Rf_allocVector(LGLSXP, n));
  double* out_mat = REAL(out_mat_s);
  int* handled = LOGICAL(handled_s);
  std::fill(handled, handled + n, 0);

  std::string native_err;
  try {
    std::vector<double> M(static_cast<std::size_t>(k) * k);
    std::vector<double> mu_row(k), y_row(k), w_row(B), ones_k(k, 1.0);
    std::vector<double> loading, resid, lo_tmp(B), hi_tmp(B), mass_tmp(B);
    RngNestedPlan nplan;

    struct RngStateGuard {
      RngStateGuard() { GetRNGstate(); }
      ~RngStateGuard() { PutRNGstate(); }
    } rng_guard;

    for (int d = 0; d < n; ++d) {
      if (rows[d] == NA_INTEGER) continue;
      const int r0 = rows[d] - 1;
      if (r0 < 0 || r0 >= n_cov) continue;
      bool diag_ok = true;
      bool all_diag = true;
      for (int r = 0; r < k; ++r) mu_row[r] = mu_mat[d + static_cast<std::size_t>(r) * n];

      if (is_sc) {
        std::copy(sc_fixed_b.begin(), sc_fixed_b.end(), M.begin());
        for (int j = 0; j < sc_J; ++j) {
          const double wj = sc_weights[r0 + static_cast<std::size_t>(j) * sc_n];
          if (wj == 0.0) continue;
          const double* rt = sc_roots[sc_index[j]];
          for (int r = 0; r < k; ++r) sc_sd[r] = rt[r0 + static_cast<std::size_t>(idx[r] - 1) * sc_n];
          const double* kb = sc_ker_b.data() + static_cast<std::size_t>(j) * k * k;
          for (int r = 0; r < k; ++r) {
            const double wsr = wj * sc_sd[r];
            for (int c = 0; c < k; ++c) {
              M[r * k + c] += wsr * sc_sd[c] * kb[r * k + c];
            }
          }
        }
        for (int r = 0; r < k; ++r) {
          for (int c = 0; c < k; ++c) {
            const double val = M[r * k + c];
            if (r == c && (!std::isfinite(val) || val <= 0.0)) diag_ok = false;
            if (r != c && val != 0.0) all_diag = false;
          }
        }
      } else {
        const double* full_cov = plain_covs[r0];
        if (!full_cov) continue;
        const int Kfull = plain_dim[r0];
        for (int r = 0; r < k; ++r) {
          const int gr = idx[r] - 1;
          for (int c = 0; c < k; ++c) {
            const int gc = idx[c] - 1;
            const double val = full_cov[gr + static_cast<std::size_t>(gc) * Kfull];
            M[r * k + c] = val;
            if (r == c && (!std::isfinite(val) || val <= 0.0)) diag_ok = false;
            if (r != c && val != 0.0) all_diag = false;
          }
        }
      }
      if (!diag_ok) continue;
      for (int j = 0; j < B; ++j) w_row[j] = w_mat[d + static_cast<std::size_t>(j) * n];

      bool ok = false;
      if (all_diag) {
        ok = true;
        for (int i = 0; i < k; ++i) {
          const double sd_i = std::sqrt(M[i * k + i]);
          if (!active[i]) {
            y_row[i] = mu_row[i] + sd_i * norm_rand();
          } else {
            double tot_i = 0.0, innov = 0.0;
            if (!rng_sel_intervals(mu_row[i], sd_i, se[i], z_cuts, B, sign, w_row.data(),
                                   lo_tmp.data(), hi_tmp.data(), mass_tmp.data(), tot_i) ||
                !rng_sample_sel_innov(lo_tmp.data(), hi_tmp.data(), mass_tmp.data(), B, sign, innov)) {
              ok = false;
              break;
            }
            y_row[i] = mu_row[i] + sd_i * innov;
          }
        }
      } else if (rng_detect_r1(M.data(), k, loading, resid)) {
        ok = rng_sample_r1(mu_row.data(), loading.data(), resid.data(), se, k,
                           z_cuts, B, sign, w_row.data(), active, budget, y_row.data());
      } else if (rng_detect_nested_unit(M.data(), se, k, nplan) ||
                 rng_detect_nested_unit(M.data(), ones_k.data(), k, nplan)) {
        ok = rng_sample_nested(mu_row.data(), nplan, se, k, z_cuts, B, sign, w_row.data(),
                               active, budget, y_row.data());
      }

      if (ok) {
        for (int r = 0; r < k; ++r) out_mat[d + static_cast<std::size_t>(r) * n] = y_row[r];
        handled[d] = 1;
      }
    }
  } catch (const std::exception& e) {
    native_err = e.what();
  } catch (...) {
    native_err = "Unexpected native error in rm_selected_joint_rng_block.";
  }
  if (!native_err.empty()) {
    UNPROTECT(2);
    Rf_error("%s", native_err.c_str());
  }

  SEXP res = PROTECT(Rf_allocVector(VECSXP, 2));
  SEXP nms = PROTECT(Rf_allocVector(STRSXP, 2));
  SET_STRING_ELT(nms, 0, Rf_mkChar("out"));
  SET_STRING_ELT(nms, 1, Rf_mkChar("handled"));
  Rf_setAttrib(res, R_NamesSymbol, nms);
  SET_VECTOR_ELT(res, 0, out_mat_s);
  SET_VECTOR_ELT(res, 1, handled_s);
  UNPROTECT(4);
  return res;
}

// ============================================================================
// 11. rm_z_cluster: fast, adaptive 1D cluster/conditional selection zplot
//     integrals for both threshold mode (grid = NULL) and density grid mode.
// ============================================================================
namespace {

// Probabilists' Gauss-Hermite nodes and weights (non-negative half; index 0 is u=0).
static constexpr double kZclGH9Nodes[5] = {
  0.0, 1.02325566378913252, 2.07684797867783011, 3.20542900285646994, 4.51274586339978267
};
static constexpr double kZclGH9Weights[5] = {
  0.406349206349206349, 0.244097502894939436, 0.049916406765217874, 0.00278914132123176863,
  0.0000223458440077465836
};

static constexpr double kZclGH15Nodes[8] = {
  0.0, 0.799129068324547999, 1.60671006902872974, 2.43243682700975804,
  3.28908242439876639, 4.19620771126901566, 5.1900935913047812, 6.36394788882983832
};
static constexpr double kZclGH15Weights[8] = {
  0.31825951825951826, 0.232462293609732233, 0.0894177953998444022, 0.0173657744921376063,
  0.00156735750354995621, 0.0000564214640518901681, 5.9754195979206049e-7, 8.58964989963327087e-10
};

static constexpr double kZclGH25Nodes[13] = {
  0.0, 0.62246227918607601, 1.24731197561678933, 1.8770583699478387,
  2.51447330395220561, 3.16277567938819257, 3.82590056997249149, 4.50892992296728519,
  5.21884809364427904, 5.96601469060670217, 6.76746496380971663, 7.65603795539307504,
  8.71759767839958744
};
static constexpr double kZclGH25Weights[13] = {
  0.24816935117648538, 0.204851025650340481, 0.114880924303951571, 0.043379970167645001,
  0.0108567559914623046, 0.00175785040526379389, 0.00017776690692652637, 0.0000106721949052025635,
  3.53015256024550478e-7, 5.73802386889937239e-9, 3.79115000047716964e-11, 7.10210303700397788e-14,
  1.5300389979986994e-17
};

// Standard QUADPACK G7-K15 constants on [-1, 1] (non-negative half; index 7 is 0).
static constexpr double kZclGKX[8] = {
  0.991455371120812639, 0.949107912342758525, 0.864864423359769073, 0.741531185599394440,
  0.586087235467691130, 0.405845151377397167, 0.207784955007898468, 0.0
};
static constexpr double kZclGKWK[8] = {
  0.022935322010529225, 0.063092092629978553, 0.104790010322250184, 0.140653259715525919,
  0.169004726639267903, 0.190350578064785410, 0.204432940075298892, 0.209482141084727828
};
static constexpr double kZclGKWG[4] = {
  0.129484966168869693, 0.279705391489276668, 0.381830050505118945, 0.417959183673469388
};

struct ZclGridRun {
  int start;
  int len;
  double z0;
  double h;      // uniform step if uniform, else 0
  double inv_h;  // 1/h if uniform
  bool uniform;
};

struct ZclGridPlan {
  const double* grid = nullptr;
  int G = 0;
  bool sorted = true;
  double g_min = 0.0;
  double g_max = 0.0;
  std::vector<ZclGridRun> runs;
};

// See `zcl_add_gaussian_grid()` for the model and derivation.
ZclGridPlan zcl_build_grid_plan(const double* grid, int G) {
  ZclGridPlan plan;
  plan.grid = grid;
  plan.G = G;
  plan.sorted = true;
  plan.g_min = plan.g_max = grid[0];
  for (int g = 0; g < G; ++g) {
    if (g > 0 && grid[g] < grid[g - 1]) plan.sorted = false;
    if (grid[g] < plan.g_min) plan.g_min = grid[g];
    if (grid[g] > plan.g_max) plan.g_max = grid[g];
  }
  int pos = 0;
  while (pos < G) {
    if (pos + 3 < G) {
      const double h = grid[pos + 1] - grid[pos];
      if (h > 0.0) {
        int end = pos + 2;
        const double tol = 1e-12 * std::max(1.0, std::fabs(h));
        while (end < G && std::fabs((grid[end] - grid[end - 1]) - h) <= tol &&
               std::fabs((grid[end] - grid[pos]) - (end - pos) * h) <= 1e-11 * std::max(1.0, std::fabs(grid[end]))) {
          ++end;
        }
        if (end - pos >= 4) {
          plan.runs.push_back({pos, end - pos, grid[pos], h, 1.0 / h, true});
          pos = end;
          continue;
        }
      }
    }
    int start = pos;
    ++pos;
    while (pos < G) {
      if (pos + 3 < G) {
        const double h = grid[pos + 1] - grid[pos];
        if (h > 0.0) {
          const double tol = 1e-12 * std::max(1.0, std::fabs(h));
          if (std::fabs((grid[pos + 2] - grid[pos + 1]) - h) <= tol &&
              std::fabs((grid[pos + 3] - grid[pos + 2]) - h) <= tol) {
            break;
          }
        }
      }
      ++pos;
    }
    plan.runs.push_back({start, pos - start, grid[start], 0.0, 0.0, false});
  }
  return plan;
}

// See `zcl_integrate_1d()` for the lower tail.
inline double zcl_norm_cdf(double z) {
  return (z <= 0.0) ? (0.5 * std::erfc(-z * kInvSqrt2)) : (1.0 - 0.5 * std::erfc(z * kInvSqrt2));
}

// See `zcl_integrate_1d()` for the upper tail.
inline double zcl_norm_sf(double z) {
  return (z >= 0.0) ? (0.5 * std::erfc(z * kInvSqrt2)) : (1.0 - 0.5 * std::erfc(-z * kInvSqrt2));
}

// See `zcl_integrate_density()` for the Gaussian density.
inline double zcl_norm_pdf(double x, double m, double s) {
  const double z = (x - m) / s;
  return (kInvSqrt2Pi / s) * std::exp(-0.5 * z * z);
}

// See `zcl_integrate_1d()` for the model and derivation.
inline double zcl_pdet(double m, double sigma, double thr) {
  const double z_lo = (-thr - m) / sigma;
  const double z_hi = (thr - m) / sigma;
  const double p = zcl_norm_cdf(z_lo) + zcl_norm_sf(z_hi);
  return std::min(1.0, std::max(0.0, p));
}

// Fast Gaussian kernel accumulation onto grid using exact outward 2-multiply recurrence on uniform runs.
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' A Gaussian grid contribution
//'
//' Accumulates one quadrature node across the z grid in `zcl_integrate_density()`.
//'
//' @section Model and estimand of a Gaussian grid contribution:
//' For location \eqn{m} and SD \eqn{\sigma} add
//' \eqn{f(x)=C\exp[-(x-m)^2/(2\sigma^2)]} to each retained grid ordinate.
//' `coeff` includes the quadrature weight, inverse selection normalizer
//' and \eqn{1/(\sigma\sqrt{2\pi})}.
//'
//' @section Derivation:
//' 1. `zcl_build_grid_plan()` identifies runs with common spacing \eqn{h}.
//'    Subtracting successive squared distances gives
//' \deqn{\frac{f(x+h)}{f(x)}=\exp[-(h(x-m)+h^2/2)/\sigma^2],\qquad \frac{f(x+2h)f(x)}{f(x+h)^2}=\exp(-h^2/\sigma^2).}
//' 2. Start nearest the peak. Multiply `e` by `r` and `r` by `run_q`
//'    for each outward step, reversing the sign of \eqn{h} on the left.
//'    Evaluate irregular points directly.
//'
//' @section What must not change:
//' The recurrence is an identity on an evenly spaced run. Omitting points
//' outside `cutoff_dist` is a numerical approximation.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-phase-ab-regressions.R`
//' * `tests/testthat/test-zplot-conditioning.R`
//' @noRd
inline void zcl_add_gaussian_grid(const ZclGridPlan& plan, const double* run_q,
                                  double m, double inv_s, double cutoff_sigma, double cutoff_dist,
                                  double coeff, double* dst) {
  if (coeff == 0.0) return;
  const double inv_s2 = inv_s * inv_s;
  const std::size_t n_runs = plan.runs.size();
  for (std::size_t r_idx = 0; r_idx < n_runs; ++r_idx) {
    const ZclGridRun& run = plan.runs[r_idx];
    if (run.uniform) {
      const double z_last = run.z0 + (run.len - 1) * run.h;
      if (m + cutoff_dist < run.z0 || m - cutoff_dist > z_last) continue;
      const double f0 = std::ceil((m - cutoff_dist - run.z0) * run.inv_h);
      const double f1 = std::floor((m + cutoff_dist - run.z0) * run.inv_h);
      const double max_idx = static_cast<double>(run.len - 1);
      if (!(f0 <= max_idx) || !(f1 >= 0.0)) continue;
      const int i0 = (f0 <= 0.0) ? 0 : static_cast<int>(f0);
      const int i1 = (f1 >= max_idx) ? (run.len - 1) : static_cast<int>(f1);
      if (i0 > i1) continue;
      // Anchor at peak index closest to m and march outward so values only decay.
      const double fm = std::round((m - run.z0) * run.inv_h);
      const int im = (fm <= static_cast<double>(i0)) ? i0
                   : ((fm >= static_cast<double>(i1)) ? i1 : static_cast<int>(fm));
      const double q = run_q[r_idx];
      const double zm = run.z0 + im * run.h;
      const double dm = (zm - m) * inv_s;
      const double em = coeff * std::exp(-0.5 * dm * dm);
      dst[run.start + im] += em;
      if (im < i1) {
        double r = std::exp(-(2.0 * (zm - m) + run.h) * (0.5 * run.h * inv_s2));
        double e = em;
        double* p = dst + run.start;
        for (int i = im + 1; i <= i1; ++i) {
          e *= r;
          p[i] += e;
          r *= q;
        }
      }
      if (im > i0) {
        double r = std::exp((2.0 * (zm - m) - run.h) * (0.5 * run.h * inv_s2));
        double e = em;
        double* p = dst + run.start;
        for (int i = im - 1; i >= i0; --i) {
          e *= r;
          p[i] += e;
          r *= q;
        }
      }
    } else {
      const double* gptr = plan.grid;
      const int end = run.start + run.len;
      for (int g = run.start; g < end; ++g) {
        const double d = (gptr[g] - m) * inv_s;
        if (std::fabs(d) <= cutoff_sigma) {
          dst[g] += coeff * std::exp(-0.5 * d * d);
        }
      }
    }
  }
}

// Cancellation-free selection normalizer A(m, sigma) = sum_b w_b [Phi(z_{b}) - Phi(z_{b-1})].
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The conditional z normalizer
//'
//' Integrates a publication weight function over the inner normal distribution.
//'
//' @section Model and estimand of the conditional z normalizer:
//' For \eqn{Z\sim N(m,\sigma^2)} and increasing z cuts, return
//' \eqn{A(m)=E[w(Z)]} at a fixed latent context.
//'
//' @section Derivation:
//' 1. Extend `cuts` by infinite endpoints. Standardize them as
//'    \eqn{a_j=(c_j-m)/\sigma}. Integrating the normal density over each
//'    bin cancels its SD factor and gives
//' \deqn{A(m)=\sum_j w_j[\Phi(a_{j+1})-\Phi(a_j)].}
//' 2. `prev_tail` and `cur_tail` hold the smaller tails. Reflect positive
//'    bins. Across zero, add the two half-erf terms when both bounds
//'    are within one SD of zero to avoid cancellation. Otherwise subtract
//'    the exterior tails from one. `zcl_log_sel_norm()` combines log interval
//'    masses from `log_norm_interval()` with a maximum-shifted sum.
//'
//' @section What must not change:
//' These cuts are already in z units and increase. The likelihood's
//' descending bin order would reverse the weights.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-phase-ab-regressions.R`
//' * `tests/testthat/test-maths-native-selection.R`
//' @noRd
inline double zcl_sel_norm(double m, double sigma, const double* cuts, int n_cuts, const double* w) {
  const double inv_s = 1.0 / sigma;
  if (n_cuts == 0) return w[0];
  double sum = 0.0;
  double prev_z = 0.0;
  double prev_tail = 0.0;
  for (int b = 0; b <= n_cuts; ++b) {
    double cur_z = 0.0;
    double cur_tail = 0.0;
    if (b < n_cuts) {
      cur_z = (cuts[b] - m) * inv_s;
      cur_tail = (cur_z <= 0.0) ? (0.5 * std::erfc(-cur_z * kInvSqrt2))
                                : (0.5 * std::erfc(cur_z * kInvSqrt2));
    }
    const double wb = w[b];
    if (wb > 0.0) {
      double pb = 0.0;
      if (b == 0) {
        pb = (cur_z <= 0.0) ? cur_tail : (1.0 - cur_tail);
      } else if (b == n_cuts) {
        pb = (prev_z > 0.0) ? prev_tail : (1.0 - prev_tail);
      } else if (prev_z > 0.0) {
        pb = prev_tail - cur_tail;
      } else if (cur_z <= 0.0) {
        pb = cur_tail - prev_tail;
      } else {
        if (-prev_z < 1.0 && cur_z < 1.0) {
          pb = 0.5 * (std::erf(cur_z * kInvSqrt2) + std::erf(-prev_z * kInvSqrt2));
        } else {
          pb = 1.0 - prev_tail - cur_tail;
        }
      }
      if (pb > 0.0) sum += wb * pb;
    }
    prev_z = cur_z;
    prev_tail = cur_tail;
  }
  return sum;
}

// Log-space fallback for log(A(m, sigma)) when zcl_sel_norm underflows.
// See `zcl_sel_norm()` for the model and derivation.
inline double zcl_log_sel_norm(double m, double sigma, const double* cuts, int n_cuts, const double* w) {
  const double inv_s = 1.0 / sigma;
  double mx = -std::numeric_limits<double>::infinity();
  double terms_stack[32];
  std::vector<double> terms_heap;
  double* terms = terms_stack;
  const int n_bins = n_cuts + 1;
  if (n_bins > 32) {
    terms_heap.resize(n_bins);
    terms = terms_heap.data();
  }
  int cnt = 0;
  for (int b = 0; b < n_bins; ++b) {
    if (!(w[b] > 0.0)) continue;
    const double lo = (b == 0) ? -std::numeric_limits<double>::infinity() : (cuts[b - 1] - m) * inv_s;
    const double hi = (b == n_cuts) ? std::numeric_limits<double>::infinity() : (cuts[b] - m) * inv_s;
    const double lp = log_norm_interval(lo, hi);
    if (!std::isfinite(lp)) continue;
    const double lv = std::log(w[b]) + lp;
    terms[cnt++] = lv;
    if (lv > mx) mx = lv;
  }
  if (cnt == 0 || !std::isfinite(mx)) return -std::numeric_limits<double>::infinity();
  double s = 0.0;
  for (int i = 0; i < cnt; ++i) s += std::exp(terms[i] - mx);
  return mx + std::log(s);
}

// Evaluate phi(u) / A(c + s*u, sigma) safely without 0/0 underflow.
// See `zcl_integrate_1d()` for the model and derivation.
inline bool zcl_eval_phi_inv_norm(double u, double c, double s, double sigma,
                                  const double* cuts, int n_cuts, const double* w,
                                  double& out_val) {
  const double m = c + s * u;
  const double norm = zcl_sel_norm(m, sigma, cuts, n_cuts, w);
  if (norm > 1e-280) {
    const double phi = kInvSqrt2Pi * std::exp(-0.5 * u * u);
    out_val = phi / norm;
    return std::isfinite(out_val);
  }
  const double log_norm = zcl_log_sel_norm(m, sigma, cuts, n_cuts, w);
  if (!std::isfinite(log_norm)) return false;
  const double lv = -0.5 * u * u - 0.5 * kLog2Pi - log_norm;
  if (lv > 700.0) return false;
  out_val = (lv < -745.0) ? 0.0 : std::exp(lv);
  return std::isfinite(out_val);
}

struct ZclPanel {
  double a;
  double b;
  double w_val;
  double d_val;
  double w_err;
  double d_err;
  double key() const { return (w_err > d_err) ? w_err : d_err; }
};

// See `zcl_integrate_1d()` for the model and derivation.
inline bool zcl_gk15_panel(double a, double b, double c, double s, double sigma,
                           const double* cuts, int n_cuts, const double* w,
                           bool want_d, double thr, ZclPanel& p) {
  const double mid = 0.5 * (a + b);
  const double half = 0.5 * (b - a);
  double kw = 0.0, gw = 0.0, kd = 0.0, gd = 0.0;

  double f0 = 0.0;
  if (!zcl_eval_phi_inv_norm(mid, c, s, sigma, cuts, n_cuts, w, f0)) return false;
  kw = kZclGKWK[7] * f0;
  gw = kZclGKWG[3] * f0;
  if (want_d) {
    const double fd0 = f0 * zcl_pdet(c + s * mid, sigma, thr);
    kd = kZclGKWK[7] * fd0;
    gd = kZclGKWG[3] * fd0;
  }
  for (int i = 0; i < 7; ++i) {
    const double dx = half * kZclGKX[i];
    const double um = mid - dx;
    const double up = mid + dx;
    double fm = 0.0, fp = 0.0;
    if (!zcl_eval_phi_inv_norm(um, c, s, sigma, cuts, n_cuts, w, fm) ||
        !zcl_eval_phi_inv_norm(up, c, s, sigma, cuts, n_cuts, w, fp)) {
      return false;
    }
    const double sw = fm + fp;
    kw += kZclGKWK[i] * sw;
    if (i & 1) gw += kZclGKWG[i >> 1] * sw;
    if (want_d) {
      const double fdm = fm * zcl_pdet(c + s * um, sigma, thr);
      const double fdp = fp * zcl_pdet(c + s * up, sigma, thr);
      const double sd = fdm + fdp;
      kd += kZclGKWK[i] * sd;
      if (i & 1) gd += kZclGKWG[i >> 1] * sd;
    }
  }
  p.a = a;
  p.b = b;
  p.w_val = half * kw;
  p.w_err = half * std::fabs(kw - gw);
  p.d_val = want_d ? (half * kd) : 0.0;
  p.d_err = want_d ? (half * std::fabs(kd - gd)) : 0.0;
  return std::isfinite(p.w_val) && std::isfinite(p.w_err) &&
         std::isfinite(p.d_val) && std::isfinite(p.d_err);
}

// Integrate E[1/A(c + s*U, sigma)] (and optionally E[pdet / A]) for U ~ N(0,1).
// Returns 0 on success, 1 on non-convergence/divergence, 2 on invalid zero weights.
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The inverse reporting mass and discovery integral
//'
//' Integrates over the latent context at a fixed study and draw.
//'
//' @section Model and estimand of the inverse reporting mass and discovery integral:
//' Let \eqn{U\sim N(0,1)}, \eqn{m=c+sU} and
//' \eqn{Z\mid U\sim N(m,\sigma^2)}. For \eqn{A(m)=E[w(Z)\mid U]} return
//' \eqn{E[1/A(m)]} and optionally \eqn{E[P(|Z|>t\mid U)/A(m)]}.
//'
//' @section Derivation:
//' 1. `zcl_pdet()` adds disjoint tails to give
//'    \eqn{D(m)=\Phi((-t-m)/\sigma)+\Phi((m-t)/\sigma)}.
//'    At `s` zero divide directly by `zcl_sel_norm()`.
//' 2. Otherwise integrate \eqn{\phi(u)(1,D(c+su))/A(c+su)}.
//'    `zcl_eval_phi_inv_norm()` can subtract log normalizers from
//'    \eqn{-(u^2+\log(2\pi))/2} before exponentiation.
//' 3. For smooth positive weights compare normal quadrature rules with
//'    9, 15 or 25 nodes. Otherwise divide a finite integration range at
//'    cuts and threshold crossings. `zcl_gk15_panel()` maps nodes by
//'    \eqn{u=(a+b)/2+(b-a)x/2}, multiplying both rules by \eqn{(b-a)/2}.
//'    Use the 15-point integral and the absolute difference from the
//'    embedded 7-point rule to guide subdivision for both outputs.
//' 4. A zero outer-bin weight makes the reciprocal grow like
//'    \eqn{\exp(s^2u^2/(2\sigma^2)+O(|u|+\log|u|))} in that tail by
//'    normal tail decay. Thus `s` greater than `sigma` implies divergence.
//'    With zero weights also check endpoint contributions and extend the
//'    range if needed.
//'
//' @section What must not change:
//' Report failure on unresolved integrals. Rule differences and endpoint
//' checks give empirical convergence diagnostics.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-phase-ab-regressions.R`
//' * `tests/testthat/test-maths-native-selection.R`
//' @noRd
int zcl_integrate_1d(double c, double s, double sigma, const double* cuts, int n_cuts,
                     const double* w, bool want_d, double thr, double rel_tol,
                     double& out_w, double& out_d) {
  double w_min = w[0], w_max = w[0];
  for (int b = 1; b <= n_cuts; ++b) {
    if (w[b] < w_min) w_min = w[b];
    if (w[b] > w_max) w_max = w[b];
  }
  if (!(w_max > 0.0) || !std::isfinite(w_max)) return 2;

  if (s == 0.0) {
    const double norm = zcl_sel_norm(c, sigma, cuts, n_cuts, w);
    if (!(norm > 0.0) || !std::isfinite(norm)) return 2;
    out_w = 1.0 / norm;
    out_d = want_d ? (zcl_pdet(c, sigma, thr) / norm) : 0.0;
    return (std::isfinite(out_w) && std::isfinite(out_d)) ? 0 : 1;
  }

  // Hard zero weight on a semi-infinite tail with s > sigma diverges.
  if ((w[0] == 0.0 || w[n_cuts] == 0.0) && s > sigma) return 1;

  // Fast GH ladder (9 -> 15 -> 25) when well-conditioned and moderately smooth.
  if (w_min > 0.0 && w_max <= 1e4 * w_min && s <= 2.2 * sigma) {
    auto eval_gh = [&](const double* nodes, const double* gw, int half_n, double& rw, double& rd) -> bool {
      const double n0 = zcl_sel_norm(c, sigma, cuts, n_cuts, w);
      if (!(n0 > 0.0)) return false;
      const double inv0 = gw[0] / n0;
      rw = inv0;
      rd = want_d ? (inv0 * zcl_pdet(c, sigma, thr)) : 0.0;
      for (int k = 1; k <= half_n; ++k) {
        const double su = s * nodes[k];
        const double mm = c - su;
        const double mp = c + su;
        const double nm = zcl_sel_norm(mm, sigma, cuts, n_cuts, w);
        const double np = zcl_sel_norm(mp, sigma, cuts, n_cuts, w);
        if (!(nm > 0.0) || !(np > 0.0)) return false;
        const double wm = gw[k] / nm;
        const double wp = gw[k] / np;
        rw += wm + wp;
        if (want_d) {
          rd += wm * zcl_pdet(mm, sigma, thr) + wp * zcl_pdet(mp, sigma, thr);
        }
      }
      return std::isfinite(rw) && std::isfinite(rd);
    };
    const double gh_tol = 0.1 * rel_tol;
    double w15 = 0.0, d15 = 0.0;
    bool have_15 = false;
    if (s <= 1.2 * sigma) {
      double w9 = 0.0, d9 = 0.0;
      if (eval_gh(kZclGH9Nodes, kZclGH9Weights, 4, w9, d9) &&
          eval_gh(kZclGH15Nodes, kZclGH15Weights, 7, w15, d15)) {
        have_15 = true;
        if (w15 > 0.0 &&
            std::fabs(w15 - w9) <= gh_tol * w15 &&
            (!want_d || std::fabs(d15 - d9) <= std::max(1e-13 * w15, gh_tol * d15))) {
          out_w = w15;
          out_d = want_d ? std::min(w15, std::max(0.0, d15)) : 0.0;
          return 0;
        }
      }
    }
    if (!have_15) have_15 = eval_gh(kZclGH15Nodes, kZclGH15Weights, 7, w15, d15);
    double w25 = 0.0, d25 = 0.0;
    if (have_15 && eval_gh(kZclGH25Nodes, kZclGH25Weights, 12, w25, d25) &&
        w25 > 0.0 &&
        std::fabs(w25 - w15) <= gh_tol * w25 &&
        (!want_d || std::fabs(d25 - d15) <= std::max(1e-13 * w25, gh_tol * d25))) {
      out_w = w25;
      out_d = want_d ? std::min(w25, std::max(0.0, d25)) : 0.0;
      return 0;
    }
  }

  // Adaptive breakpoint-seeded Gauss-Kronrod G7-K15 on [u_lo, u_hi] (stack-allocated, zero heap).
  double U = 9.0;
  double tail_scale = 1.0;
  if (w_min > 0.0) {
    const double tail_need = std::max(28.0, 6.0 - std::log(rel_tol));
    U = std::min(35.0, std::max(8.5, std::sqrt(2.0 * (tail_need + std::max(0.0, std::log(w_max / w_min))))));
  } else {
    const double r = s / sigma;
    tail_scale = (r < 1.0 - 1e-12) ? (1.0 / std::sqrt(1.0 - r * r)) : 20.0;
    double max_shift = 0.0;
    for (int k = 0; k < n_cuts; ++k) {
      const double sh = std::fabs(cuts[k] - c) / s;
      if (sh > max_shift) max_shift = sh;
    }
    U = std::min(120.0, 10.0 * tail_scale + std::min(40.0, max_shift) + 5.0);
  }

  auto run_adaptive = [&](double u_lo, double u_hi, double& res_w, double& res_d) -> bool {
    double pts[64];
    int n_pts = 0;
    auto push_pt = [&](double x) {
      if (n_pts < 64 && x > u_lo && x < u_hi) pts[n_pts++] = x;
    };
    pts[n_pts++] = u_lo;
    pts[n_pts++] = u_hi;
    push_pt(0.0);
    const double wid = sigma / s;
    const double min_sep = std::max(0.25, 1.5 * wid);
    if (n_cuts > 0) {
      // Seed endpoints of the cutoff band and any well-separated interior cuts.
      const double u_first = (cuts[0] - c) / s;
      const double u_last = (cuts[n_cuts - 1] - c) / s;
      push_pt(u_first);
      push_pt(u_last);
      double last_added = u_first;
      for (int k = 1; k + 1 < n_cuts; ++k) {
        const double uk = (cuts[k] - c) / s;
        if (uk - last_added >= min_sep && u_last - uk >= min_sep) {
          push_pt(uk);
          last_added = uk;
        }
      }
      if (w_min > 0.0 && w_max > 1e4 * w_min) {
        const double shift = std::sqrt(2.0 * std::log(w_max / w_min)) * wid;
        push_pt(u_first - shift);
        push_pt(u_last + shift);
      }
    }
    if (want_d) {
      push_pt((-thr - c) / s);
      push_pt((thr - c) / s);
    }
    std::sort(pts, pts + n_pts);
    double uniq[64];
    int n_uniq = 0;
    for (int i = 0; i < n_pts; ++i) {
      const double x = pts[i];
      if (n_uniq == 0 || x - uniq[n_uniq - 1] > 1e-11 * std::max(1.0, std::fabs(x))) {
        uniq[n_uniq++] = x;
      }
    }
    if (n_uniq < 2) return false;
    uniq[n_uniq - 1] = u_hi;

    ZclPanel panels[256];
    int n_panels = 0;
    double tot_w = 0.0, tot_d = 0.0, err_w = 0.0, err_d = 0.0;
    for (int i = 0; i + 1 < n_uniq; ++i) {
      ZclPanel p;
      if (!zcl_gk15_panel(uniq[i], uniq[i + 1], c, s, sigma, cuts, n_cuts, w, want_d, thr, p)) {
        return false;
      }
      tot_w += p.w_val;
      tot_d += p.d_val;
      err_w += p.w_err;
      err_d += p.d_err;
      panels[n_panels++] = p;
    }

    auto converged = [&](double factor) -> bool {
      if (!(tot_w > 0.0) || !std::isfinite(tot_w)) return false;
      const bool w_ok = (err_w <= std::max(1e-13, factor * rel_tol * tot_w));
      const bool d_ok = !want_d || (err_d <= std::max(1e-13 * std::max(1.0, tot_w), factor * rel_tol * std::max(0.0, tot_d)));
      return w_ok && d_ok;
    };

    while (!converged(0.25) && n_panels < 256) {
      int best = -1;
      double best_key = -1.0;
      for (int i = 0; i < n_panels; ++i) {
        const double k = panels[i].key();
        const double width = panels[i].b - panels[i].a;
        if (k > best_key && width > 1e-13 * std::max(1.0, std::max(std::fabs(panels[i].a), std::fabs(panels[i].b)))) {
          best_key = k;
          best = i;
        }
      }
      if (best < 0 || !(best_key > 0.0)) break;
      const ZclPanel old = panels[best];
      const double mid = 0.5 * (old.a + old.b);
      ZclPanel left, right;
      if (!zcl_gk15_panel(old.a, mid, c, s, sigma, cuts, n_cuts, w, want_d, thr, left) ||
          !zcl_gk15_panel(mid, old.b, c, s, sigma, cuts, n_cuts, w, want_d, thr, right)) {
        return false;
      }
      tot_w += (left.w_val + right.w_val) - old.w_val;
      tot_d += (left.d_val + right.d_val) - old.d_val;
      err_w += (left.w_err + right.w_err) - old.w_err;
      err_d += (left.d_err + right.d_err) - old.d_err;
      if (err_w < 0.0) err_w = 0.0;
      if (err_d < 0.0) err_d = 0.0;
      panels[best] = left;
      panels[n_panels++] = right;
    }

    if (!converged(1.0)) return false;
    res_w = tot_w;
    res_d = want_d ? std::min(tot_w, std::max(0.0, tot_d)) : 0.0;
    return true;
  };

  double rw = 0.0, rd = 0.0;
  if (!run_adaptive(-U, U, rw, rd)) return 1;
  if (w_min == 0.0) {
    double fl = 0.0, fr = 0.0;
    if (!zcl_eval_phi_inv_norm(-U, c, s, sigma, cuts, n_cuts, w, fl) ||
        !zcl_eval_phi_inv_norm(U, c, s, sigma, cuts, n_cuts, w, fr)) {
      return 1;
    }
    if (std::max(fl, fr) * tail_scale > 1e-6 * rel_tol * rw) {
      const double U2 = std::min(250.0, 2.0 * U);
      if (U2 <= U || !run_adaptive(-U2, U2, rw, rd)) return 1;
      if (!zcl_eval_phi_inv_norm(-U2, c, s, sigma, cuts, n_cuts, w, fl) ||
          !zcl_eval_phi_inv_norm(U2, c, s, sigma, cuts, n_cuts, w, fr) ||
          std::max(fl, fr) * tail_scale > 1e-4 * rel_tol * rw) {
        return 1;
      }
    }
  }
  out_w = rw;
  out_d = rd;
  return 0;
}

// Compute density integral I(z_g) = int phi(u) * N(z_g | c + s*u, sigma^2) / A(c + s*u, sigma) du
// for g = 0..G-1 (unmultiplied by w_grid).
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The reporting density integral
//'
//' Computes the continuous part of the z curve before applying numerator weights.
//'
//' @section Model and estimand of the reporting density integral:
//' With \eqn{m=c+sU}, \eqn{U\sim N(0,1)}, let \eqn{Z\mid m\sim N(m,\sigma^2)}
//' and \eqn{A(m)=E[w(Z)\mid m]}. Before applying grid weights compute
//' \eqn{I(z)=E[\phi((z-m)/\sigma)/(\sigma A(m))]} at the required points.
//'
//' @section Derivation:
//' 1. A fixed mean gives one normal density divided by `norm`.
//'    Otherwise try Gaussian quadrature in `U`, accumulating each kernel
//'    via `zcl_add_gaussian_grid()`. A further route halves the trapezoid
//'    spacing in mean coordinates, using \eqn{\phi((m-c)/s)/s} for
//'    the transformed outer density.
//' 2. For the pointwise route, complete the square. With
//'    \eqn{v=s^2+\sigma^2}, \eqn{m_*=c+s^2(z-c)/v} and
//'    \eqn{s_*=s\sigma/\sqrt v}, write \eqn{\phi_a} for a centered
//'    normal density with SD \eqn{a}. Then
//' \deqn{\phi_s(m-c)\phi_\sigma(z-m)=\phi_{\sqrt v}(z-c)\phi_{s_*}(m-m_*).}
//' 3. The first factor gives `log_base` on the log scale. Pass `m_star`,
//'    `s_eff` to `zcl_integrate_1d()` for `inv_mean` under the second.
//'    Exponentiate their summed logs.
//'
//' @section What must not change:
//' The inverse normalizer still uses the original inner SD. The conditional
//' outer SD is smaller, so density evaluation may succeed even when total
//' extrapolated mass diverges.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-phase-ab-regressions.R`
//' * `tests/testthat/test-maths-native-selection.R`
//' * `maths/checks/native-gaussian.wl`
//' @noRd
int zcl_integrate_density(double c, double s, double sigma, const double* cuts, int n_cuts,
                          const double* w, const ZclGridPlan& gplan, double rel_tol,
                          const double* w_grid_row, int w_grid_stride,
                          std::vector<double>& out_row, std::vector<double>& scratch_prev,
                          std::vector<double>& run_q) {
  const int G = gplan.G;
  const double* grid = gplan.grid;
  double w_min = w[0], w_max = w[0];
  for (int b = 1; b <= n_cuts; ++b) {
    if (w[b] < w_min) w_min = w[b];
    if (w[b] > w_max) w_max = w[b];
  }
  if (!(w_max > 0.0) || !std::isfinite(w_max)) return 2;

  const double inv_s = 1.0 / sigma;
  const double pdf_scale = kInvSqrt2Pi * inv_s;

  if (s == 0.0) {
    const double norm = zcl_sel_norm(c, sigma, cuts, n_cuts, w);
    if (!(norm > 0.0) || !std::isfinite(norm)) return 2;
    const double inv_norm = 1.0 / norm;
    for (int g = 0; g < G; ++g) {
      if (w_grid_row != nullptr && w_grid_row[static_cast<std::size_t>(g) * w_grid_stride] == 0.0) {
        out_row[g] = 0.0;
        continue;
      }
      out_row[g] = zcl_norm_pdf(grid[g], c, sigma) * inv_norm;
    }
    return 0;
  }

  // Precompute q = exp(-h^2 / sigma^2) once per (study, draw) for all uniform grid runs.
  const double inv_s2 = inv_s * inv_s;
  for (std::size_t r = 0; r < gplan.runs.size(); ++r) {
    if (gplan.runs[r].uniform) {
      const double h = gplan.runs[r].h;
      run_q[r] = std::exp(-(h * h) * inv_s2);
    }
  }
  const double cutoff_sigma = std::min(12.0, std::sqrt(2.0 * std::max(18.0, 5.0 - std::log(rel_tol))));
  const double cutoff_dist = cutoff_sigma * sigma;

  // Tier 1: Fast forward GH ladder (9 -> 15 -> 25) with outward 2-multiply grid recurrence.
  if (w_min > 0.0 && w_max <= 1e4 * w_min && s <= 2.2 * sigma) {
    auto eval_gh_grid = [&](const double* nodes, const double* gw, int half_n,
                            std::vector<double>& dst) -> bool {
      std::fill(dst.begin(), dst.end(), 0.0);
      const double n0 = zcl_sel_norm(c, sigma, cuts, n_cuts, w);
      if (!(n0 > 0.0)) return false;
      zcl_add_gaussian_grid(gplan, run_q.data(), c, inv_s, cutoff_sigma, cutoff_dist,
                            (gw[0] / n0) * pdf_scale, dst.data());
      for (int k = 1; k <= half_n; ++k) {
        const double su = s * nodes[k];
        const double mm = c - su;
        const double mp = c + su;
        const double nm = zcl_sel_norm(mm, sigma, cuts, n_cuts, w);
        const double np = zcl_sel_norm(mp, sigma, cuts, n_cuts, w);
        if (!(nm > 0.0) || !(np > 0.0)) return false;
        zcl_add_gaussian_grid(gplan, run_q.data(), mm, inv_s, cutoff_sigma, cutoff_dist,
                              (gw[k] / nm) * pdf_scale, dst.data());
        zcl_add_gaussian_grid(gplan, run_q.data(), mp, inv_s, cutoff_sigma, cutoff_dist,
                              (gw[k] / np) * pdf_scale, dst.data());
      }
      return true;
    };
    auto check_pair = [&](const std::vector<double>& cur, const std::vector<double>& prev) -> bool {
      double peak = 0.0, max_diff = 0.0;
      for (int g = 0; g < G; ++g) {
        if (cur[g] > peak) peak = cur[g];
        const double df = std::fabs(cur[g] - prev[g]);
        if (df > max_diff) max_diff = df;
      }
      return (peak > 1e-12 && std::isfinite(peak) && max_diff <= 0.1 * rel_tol * peak);
    };
    bool have_15 = false;
    if (s <= 1.2 * sigma) {
      if (eval_gh_grid(kZclGH9Nodes, kZclGH9Weights, 4, scratch_prev) &&
          eval_gh_grid(kZclGH15Nodes, kZclGH15Weights, 7, out_row)) {
        have_15 = true;
        if (check_pair(out_row, scratch_prev)) return 0;
      }
    }
    if (!have_15) {
      have_15 = eval_gh_grid(kZclGH15Nodes, kZclGH15Weights, 7, scratch_prev);
    } else {
      scratch_prev.swap(out_row);
    }
    if (have_15 && eval_gh_grid(kZclGH25Nodes, kZclGH25Weights, 12, out_row) &&
        check_pair(out_row, scratch_prev)) {
      return 0;
    }
  }

  // Tier 2: Spectral m-space halving trapezoidal rule for dense grids when s >= 0.5 * sigma.
  if (w_min > 0.0 && s >= 0.5 * sigma && G >= 8) {
    const double tail_need = std::max(28.0, 6.0 - std::log(rel_tol));
    const double R = std::min(35.0, std::max(8.5, std::sqrt(2.0 * (tail_need + std::max(0.0, std::log(w_max / w_min))))));
    const double m_lo = std::max(c - s * R, gplan.g_min - R * sigma);
    const double m_hi = std::min(c + s * R, gplan.g_max + R * sigma);
    const double bw = std::min(s, sigma);
    const double h_target = 0.6 * bw;
    if (m_lo < m_hi && h_target > 0.0) {
      const double span = m_hi - m_lo;
      const int n0 = std::max(16, static_cast<int>(std::ceil(span / h_target)));
      if (n0 <= 4 * G && n0 <= 512) {
        const double inv_outer = 1.0 / s;
        const double outer_pdf_scale = kInvSqrt2Pi * inv_outer;
        const double trap_cutoff = std::max(cutoff_sigma, R);
        const double trap_dist = trap_cutoff * sigma;

        auto eval_F = [&](double m, double& out_F) -> bool {
          const double norm = zcl_sel_norm(m, sigma, cuts, n_cuts, w);
          if (!(norm > 0.0)) return false;
          const double u = (m - c) * inv_outer;
          out_F = (outer_pdf_scale * std::exp(-0.5 * u * u)) / norm;
          return std::isfinite(out_F);
        };

        std::fill(scratch_prev.begin(), scratch_prev.end(), 0.0);
        double h = span / n0;
        double F_lo = 0.0, F_hi = 0.0;
        bool ok = true;
        for (int q = 0; q <= n0; ++q) {
          const double m = (q == n0) ? m_hi : (m_lo + q * h);
          double F = 0.0;
          if (!eval_F(m, F)) { ok = false; break; }
          if (q == 0) F_lo = F;
          if (q == n0) F_hi = F;
          const double wt = ((q == 0 || q == n0) ? 0.5 : 1.0) * h * F;
          zcl_add_gaussian_grid(gplan, run_q.data(), m, inv_s, trap_cutoff, trap_dist,
                                wt * pdf_scale, scratch_prev.data());
        }

        if (ok) {
          int n_cur = n0;
          for (int refine = 0; refine < 5 && n_cur <= 2048; ++refine) {
            const double h_new = 0.5 * h;
            for (int g = 0; g < G; ++g) out_row[g] = 0.5 * scratch_prev[g];
            for (int q = 0; q < n_cur; ++q) {
              const double m = m_lo + (q + 0.5) * h;
              double F = 0.0;
              if (!eval_F(m, F)) { ok = false; break; }
              zcl_add_gaussian_grid(gplan, run_q.data(), m, inv_s, trap_cutoff, trap_dist,
                                    (h_new * F) * pdf_scale, out_row.data());
            }
            if (!ok) break;
            double peak = 0.0, max_diff = 0.0;
            for (int g = 0; g < G; ++g) {
              if (out_row[g] > peak) peak = out_row[g];
              const double df = std::fabs(out_row[g] - scratch_prev[g]);
              if (df > max_diff) max_diff = df;
            }
            if (peak > 1e-12 && std::isfinite(peak) && max_diff <= 0.25 * rel_tol * peak) {
              double edge_lo = 0.0, edge_hi = 0.0;
              for (int g = 0; g < G; ++g) {
                const double d0 = (grid[g] - m_lo) * inv_s;
                if (std::fabs(d0) <= trap_cutoff) {
                  const double v = F_lo * pdf_scale * std::exp(-0.5 * d0 * d0);
                  if (v > edge_lo) edge_lo = v;
                }
                const double d1 = (grid[g] - m_hi) * inv_s;
                if (std::fabs(d1) <= trap_cutoff) {
                  const double v = F_hi * pdf_scale * std::exp(-0.5 * d1 * d1);
                  if (v > edge_hi) edge_hi = v;
                }
              }
              if (std::max(edge_lo, edge_hi) * bw <= 1e-8 * rel_tol * peak) {
                return 0;
              }
              break;
            }
            scratch_prev.swap(out_row);
            h = h_new;
            n_cur *= 2;
          }
        }
      }
    }
  }

  // Tier 3: Exact conditioned per-grid-point solver (s_eff = s*sigma/sd_tot < sigma always).
  const double sd_tot = std::hypot(sigma, s);
  const double gain = (s / sd_tot) * (s / sd_tot);
  const double s_eff = (s * sigma) / sd_tot;
  const double log_sd_tot = std::log(sd_tot);
  for (int g = 0; g < G; ++g) {
    if (w_grid_row != nullptr && w_grid_row[static_cast<std::size_t>(g) * w_grid_stride] == 0.0) {
      out_row[g] = 0.0;
      continue;
    }
    const double z_tot = (grid[g] - c) / sd_tot;
    const double log_base = -0.5 * z_tot * z_tot - 0.5 * kLog2Pi - log_sd_tot;
    if (w_min > 0.0 && log_base - std::log(w_min) < -745.0) {
      out_row[g] = 0.0;
      continue;
    }
    const double m_star = c + gain * (grid[g] - c);
    double inv_mean = 0.0, dummy_d = 0.0;
    const int rc = zcl_integrate_1d(m_star, s_eff, sigma, cuts, n_cuts, w,
                                    false, 0.0, rel_tol, inv_mean, dummy_d);
    if (rc != 0) return rc;
    const double lv = log_base + std::log(inv_mean);
    if (!std::isfinite(lv)) return 1;
    out_row[g] = (lv < -745.0) ? 0.0 : std::exp(lv);
    if (!std::isfinite(out_row[g])) return 1;
  }
  return 0;
}

} // namespace

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The clustered z curve
//'
//' Evaluates `.z_cluster()` and the estimate-depth integral of `.z_conditional_selected()`.
//'
//' @section Model and estimand of the clustered z curve:
//' At one posterior draw and study let \eqn{m=c+sU} for a standard normal
//' context, with `center` \eqn{c} and `outer` \eqn{s}. The unselected z
//' score has conditional density \eqn{f_m=N(m,\sigma^2)} with `inner` SD
//' \eqn{\sigma}. Write \eqn{A(m)=\int w(z)f_m(z)\,dz}. Return study
//' averages of fitted densities or extrapolated intensities on a grid,
//' or of extrapolated mass and two-sided tail mass.
//'
//' @section Derivation:
//' 1. For a new cluster, divide the location and between-cluster SD by
//'    the SE \eqn{e} to get \eqn{c,s}. With within-cluster variance \eqn{h},
//'    \eqn{\sigma=\sqrt{1+h/e^2}}. Extrapolation removes the regression bias shift.
//' 2. At estimate depth, condition on the fitted cluster center \eqn{b}
//'    and observation \eqn{y}. Put \eqn{d=e^2} for every case power and
//'    \eqn{k=h/(h+d)}. Gaussian updating gives \eqn{c=[b+k(y-b)]/e},
//'    \eqn{s=\sqrt{kd}/e}. Fresh sampling error has \eqn{\sigma=1}.
//' 3. Conditional selection normalizes each row before averaging. Given
//'    context, all other independent normalized rows integrate to one.
//'    `zcl_integrate_density()` gives \eqn{E[f_m(z)/A(m)]}. Multiply by
//'    `w_grid` for fitted ordinates and omit this multiplier for extrapolation.
//' 4. Integrating the extrapolated intensity over the line and over
//'    \eqn{|z|>t} gives the pair in `zcl_integrate_1d()`. For exempt or
//'    unit-weight rows use \eqn{N(c,s^2+\sigma^2)} directly.
//' 5. Multiply the study totals by `inv_K`. A failure identifies draw,
//'    study and cause instead of giving a usable partial mean.
//'
//' @section What must not change:
//' Keep the denominator inside the context integral. The tail output is
//' an unnormalized mass. Preserve each grid point's requested side.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-phase-ab-regressions.R`
//' * `tests/testthat/test-maths-native-selection.R`
//' * `tests/testthat/test-zplot-conditioning.R`
//' @noRd
extern "C" SEXP rm_z_cluster(SEXP center_s, SEXP outer_s, SEXP inner_s, SEXP cuts_s,
                             SEXP weights_s, SEXP exempt_s, SEXP grid_s, SEXP w_grid_s,
                             SEXP threshold_s, SEXP rel_tol_s) {
  if (TYPEOF(center_s) != REALSXP || !Rf_isMatrix(center_s) ||
      TYPEOF(outer_s) != REALSXP || !Rf_isMatrix(outer_s) ||
      TYPEOF(inner_s) != REALSXP || !Rf_isMatrix(inner_s) ||
      TYPEOF(cuts_s) != REALSXP ||
      TYPEOF(weights_s) != REALSXP || !Rf_isMatrix(weights_s) ||
      TYPEOF(exempt_s) != LGLSXP ||
      TYPEOF(threshold_s) != REALSXP || Rf_length(threshold_s) != 1 ||
      TYPEOF(rel_tol_s) != REALSXP || Rf_length(rel_tol_s) != 1) {
    Rf_error("Invalid arguments to rm_z_cluster.");
  }
  const int M = Rf_nrows(center_s);
  const int K = Rf_ncols(center_s);
  if (Rf_nrows(outer_s) != M || Rf_ncols(outer_s) != K ||
      Rf_nrows(inner_s) != M || Rf_ncols(inner_s) != K ||
      Rf_nrows(weights_s) != M || Rf_length(exempt_s) != K || K < 1) {
    Rf_error("Dimension mismatch in rm_z_cluster.");
  }
  const int n_cuts = Rf_length(cuts_s);
  const int n_bins = Rf_ncols(weights_s);
  if (n_bins != n_cuts + 1 || n_bins < 1) {
    Rf_error("Selection cuts and weight columns do not match in rm_z_cluster.");
  }
  const bool density_mode = (grid_s != R_NilValue);
  int G = 0;
  const double* grid = nullptr;
  const double* w_grid = nullptr;
  if (density_mode) {
    if (TYPEOF(grid_s) != REALSXP || Rf_length(grid_s) < 1) {
      Rf_error("Invalid grid in rm_z_cluster.");
    }
    G = Rf_length(grid_s);
    grid = REAL(grid_s);
    if (w_grid_s != R_NilValue) {
      if (TYPEOF(w_grid_s) != REALSXP || !Rf_isMatrix(w_grid_s) ||
          Rf_nrows(w_grid_s) != M || Rf_ncols(w_grid_s) != G) {
        Rf_error("Invalid w_grid in rm_z_cluster.");
      }
      w_grid = REAL(w_grid_s);
      const std::size_t nw = static_cast<std::size_t>(M) * G;
      for (std::size_t k = 0; k < nw; ++k) {
        if (!std::isfinite(w_grid[k]) || w_grid[k] < 0.0) {
          Rf_error("Invalid w_grid value in rm_z_cluster.");
        }
      }
    }
  }
  const double thr = REAL(threshold_s)[0];
  const double rel_tol = REAL(rel_tol_s)[0];
  if (!(rel_tol > 0.0) || !std::isfinite(rel_tol) ||
      (!density_mode && (!(thr > 0.0) || !std::isfinite(thr)))) {
    Rf_error("Invalid tolerance or threshold in rm_z_cluster.");
  }

  const double* center = REAL(center_s);
  const double* outer = REAL(outer_s);
  const double* inner = REAL(inner_s);
  const double* cuts = REAL(cuts_s);
  const double* weights = REAL(weights_s);
  const int* exempt = LOGICAL(exempt_s);

  for (int k = 0; k < n_cuts; ++k) {
    if (!std::isfinite(cuts[k]) || (k > 0 && cuts[k] < cuts[k - 1])) {
      Rf_error("Selection cuts must be finite and non-decreasing in rm_z_cluster.");
    }
  }
  ZclGridPlan gplan;
  if (density_mode) {
    for (int g = 0; g < G; ++g) {
      if (!std::isfinite(grid[g])) Rf_error("Non-finite grid value in rm_z_cluster.");
    }
    gplan = zcl_build_grid_plan(grid, G);
  }

  const int out_cols = density_mode ? G : 2;
  SEXP out_s = PROTECT(Rf_allocMatrix(REALSXP, M, out_cols));
  double* out = REAL(out_s);
  std::fill(out, out + static_cast<std::size_t>(M) * out_cols, 0.0);

  int fail_study = 0;
  int fail_draw = 0;
  int fail_code = 0;
  std::string native_err;

  try {
    std::vector<unsigned char> affected(M, 0);
    std::vector<double> w_rows(static_cast<std::size_t>(M) * n_bins);
    for (int i = 0; i < M; ++i) {
      bool diff = false;
      for (int b = 0; b < n_bins; ++b) {
        const double wb = weights[i + static_cast<std::size_t>(b) * M];
        if (!std::isfinite(wb) || wb < 0.0) {
          throw std::runtime_error("Invalid selection weight in rm_z_cluster.");
        }
        if (wb != 1.0) diff = true;
        w_rows[static_cast<std::size_t>(i) * n_bins + b] = wb;
      }
      affected[i] = diff ? 1 : 0;
    }

    std::vector<double> dens_row(density_mode ? G : 1);
    std::vector<double> scratch_prev(density_mode ? G : 1);
    std::vector<double> run_q(density_mode ? gplan.runs.size() : 1, 0.0);

    for (int j = 0; j < K && fail_code == 0; ++j) {
      if ((j & 3) == 0) R_CheckUserInterrupt();
      const bool is_exempt = (exempt[j] == TRUE);
      const std::size_t col_off = static_cast<std::size_t>(j) * M;
      for (int i = 0; i < M; ++i) {
        const double c = center[i + col_off];
        const double s = outer[i + col_off];
        const double sig = inner[i + col_off];
        if (!std::isfinite(c) || !std::isfinite(s) || s < 0.0 || !std::isfinite(sig) || !(sig > 0.0)) {
          fail_study = j + 1;
          fail_draw = i + 1;
          fail_code = 1;
          break;
        }
        if (is_exempt || !affected[i]) {
          const double sd_tot = std::hypot(sig, s);
          if (!density_mode) {
            out[i] += 1.0;
            out[i + M] += zcl_pdet(c, sd_tot, thr);
          } else {
            for (int g = 0; g < G; ++g) {
              out[i + static_cast<std::size_t>(g) * M] += zcl_norm_pdf(grid[g], c, sd_tot);
            }
          }
          continue;
        }
        const double* wi = &w_rows[static_cast<std::size_t>(i) * n_bins];
        if (!density_mode) {
          double rw = 0.0, rd = 0.0;
          const int rc = zcl_integrate_1d(c, s, sig, cuts, n_cuts, wi, true, thr, rel_tol, rw, rd);
          if (rc != 0) {
            fail_study = j + 1;
            fail_draw = i + 1;
            fail_code = rc;
            break;
          }
          out[i] += rw;
          out[i + M] += rd;
        } else {
          const double* wg_row = (w_grid != nullptr) ? (w_grid + i) : nullptr;
          const int rc = zcl_integrate_density(c, s, sig, cuts, n_cuts, wi, gplan, rel_tol,
                                               wg_row, M, dens_row, scratch_prev, run_q);
          if (rc != 0) {
            fail_study = j + 1;
            fail_draw = i + 1;
            fail_code = rc;
            break;
          }
          if (w_grid != nullptr) {
            for (int g = 0; g < G; ++g) {
              out[i + static_cast<std::size_t>(g) * M] += dens_row[g] * w_grid[i + static_cast<std::size_t>(g) * M];
            }
          } else {
            for (int g = 0; g < G; ++g) {
              out[i + static_cast<std::size_t>(g) * M] += dens_row[g];
            }
          }
        }
      }
    }

    if (fail_code == 0) {
      const double inv_K = 1.0 / static_cast<double>(K);
      const std::size_t total = static_cast<std::size_t>(M) * out_cols;
      for (std::size_t idx = 0; idx < total; ++idx) out[idx] *= inv_K;
    }
  } catch (const std::exception& e) {
    native_err = e.what();
  } catch (...) {
    native_err = "Unexpected native error in rm_z_cluster.";
  }
  if (!native_err.empty()) {
    UNPROTECT(1);
    Rf_error("%s", native_err.c_str());
  }

  SEXP res = PROTECT(Rf_allocVector(VECSXP, 4));
  SEXP nms = PROTECT(Rf_allocVector(STRSXP, 4));
  SET_STRING_ELT(nms, 0, Rf_mkChar("values"));
  SET_STRING_ELT(nms, 1, Rf_mkChar("fail_study"));
  SET_STRING_ELT(nms, 2, Rf_mkChar("fail_draw"));
  SET_STRING_ELT(nms, 3, Rf_mkChar("fail_code"));
  Rf_setAttrib(res, R_NamesSymbol, nms);
  SET_VECTOR_ELT(res, 0, out_s);
  SET_VECTOR_ELT(res, 1, Rf_ScalarInteger(fail_study));
  SET_VECTOR_ELT(res, 2, Rf_ScalarInteger(fail_draw));
  SET_VECTOR_ELT(res, 3, Rf_ScalarInteger(fail_code));
  UNPROTECT(3);
  return res;
}

namespace {

// Probability of an interval of the standard normal from the log tails of its
// endpoints. Subtract on the side with the smaller CDF.
// See `rm_selection_step()` for the paired log tails.
struct LogTails {
  double x, lower, upper;
  explicit LogTails(double x_) : x(x_) { Rf_pnorm_both(x_, &lower, &upper, 2, 1); }
};

// See `rm_selection_step()` for the model and derivation.
inline double log_interval_mass(const LogTails& lo, const LogTails& hi) {
  if (!(lo.x < hi.x)) return R_NegInf;
  const double big = lo.x > 0.0 ? lo.upper : hi.lower;
  const double small = lo.x > 0.0 ? hi.upper : lo.lower;
  return big + std::log(-std::expm1(small - big));
}

// See `rm_selection_step()` for the model and derivation.
inline double log_add(double x, double y) {
  const double largest = std::max(x, y);
  return std::isfinite(largest) ? largest + std::log1p(std::exp(-std::fabs(x - y))) : largest;
}

// Both tails of the standard normal at x. The smaller one keeps its digits.
// See `rm_selection_step()` for the model and derivation.
struct Tails {
  double x, lower, upper;
  explicit Tails(double x_) : x(x_) {
    const double small = 0.5 * std::erfc(std::fabs(x_) * kInvSqrt2);
    lower = x_ > 0.0 ? 1.0 - small : small;
    upper = x_ > 0.0 ? small : 1.0 - small;
  }
};
inline double interval_mass(const Tails& lo, const Tails& hi) {
  if (!(lo.x < hi.x)) return 0.0;
  return lo.x > 0.0 ? lo.upper - hi.upper : hi.lower - lo.lower;
}

// Log masses on the scale of probabilities. Masses near the smallest double return false and need log tails.
// See `rm_selection_step()` for the model and derivation.
inline bool step_masses(double mu, double s, const double* edges, const double* weight, int n, int bins,
                        bool split, double limit, double& mass, double& lower, double& upper) {
  double sum = 0.0, below = 0.0, above = 0.0;
  const Tails z(split ? (limit - mu) / s : 0.0);
  Tails hi((edges[0] - mu) / s);
  for (int j = 0; j < bins; ++j) {
    const Tails lo((edges[j + 1] - mu) / s);
    const double w = weight[static_cast<R_xlen_t>(j) * n], bin = w * interval_mass(lo, hi);
    sum += bin;
    if (split) {
      if (z.x >= hi.x) {
        below += bin;
      } else if (z.x <= lo.x) {
        above += bin;
      } else {
        below += w * interval_mass(lo, z);
        above += w * interval_mass(z, hi);
      }
    }
    hi = lo;
  }
  if (!(sum > 1e-280) || (split && !(std::min(below, above) > 1e-280))) return false;
  mass = std::log(sum);
  if (split) {
    lower = std::log(below);
    upper = std::log(above);
  }
  return std::isfinite(mass);
}

}  // namespace

// ---------------------------------------------------------------------------
// Step-weighted normal rows: normalizer, tail masses at a limit, and the
// standardized first two moments. Bins are ordered from the largest edge.
// ---------------------------------------------------------------------------
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The step-weighted moments and tails
//'
//' Splits a selected normal row at the limit supplied by `.selection_step()`.
//'
//' @section Model and estimand of the step-weighted moments and tails:
//' Let \eqn{X=\mu+sU}, \eqn{s>0}, \eqn{U\sim N(0,1)}. Give descending bins
//' weights \eqn{w_j} with \eqn{A=E[w(X)]}. With `mass_only` return just
//' \eqn{\log A}. Otherwise also return mean and variance under \eqn{w\,dP/A}
//' and both unnormalized log tail masses at `limit`, or two \eqn{-\infty}
//' placeholders if no limit is supplied.
//'
//' @section Derivation:
//' 1. Standardize descending `edges` to \eqn{a_j}. The density factor
//'    \eqn{1/s} cancels the Jacobian. Bin mass is
//'    \eqn{w_j[\Phi(a_j)-\Phi(a_{j+1})]}. `log_interval_mass()` differences
//'    probabilities on the log scale as in `log_norm_interval()`. `log_add()` combines log masses
//'    \eqn{x,y} as \eqn{\max(x,y)+\log(1+\exp(-|x-y|))}.
//'    Split only the bin crossing `limit` for `lower` and `upper`. Masses above \eqn{10^{-280}} do not need the log scale
//'    until their last step (`step_masses()`).
//' 2. Integrate \eqn{u\phi=-\phi'} and \eqn{u^2\phi=\phi-(u\phi)'}.
//'    The infinite endpoints vanish. Adjacent bins give
//' \deqn{\delta_j=(w_j-w_{j+1})\phi(a_{j+1})/A,\qquad E_w U=\sum_j\delta_j,\qquad E_w U^2=1+\sum_j a_{j+1}\delta_j.}
//' 3. Thus `first` and `second` give \eqn{\mu+s\,\mathrm{first}} and
//'    \eqn{s^2(1+\mathrm{second}-\mathrm{first}^2)}.
//'
//' @section What must not change:
//' At a supplied limit the tails sum to \eqn{A} on the probability scale.
//' `.selection_step()` handles a scalar zero SD as a point mass, but zeros
//' in an SD vector reach this positive-SD calculation and can lose the atom.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-maths-native-selection.R`
//' * `maths/checks/native-gaussian.wl`
//' @noRd
extern "C" SEXP rm_selection_step(SEXP mu_s, SEXP sd_s, SEXP edges_s, SEXP weight_s,
                                  SEXP limit_s, SEXP mass_only_s) {
  const int n = Rf_length(mu_s);
  const int bins = Rf_length(edges_s) - 1;
  const int n_sd = Rf_length(sd_s);
  if (TYPEOF(mu_s) != REALSXP || TYPEOF(sd_s) != REALSXP || TYPEOF(edges_s) != REALSXP ||
      TYPEOF(weight_s) != REALSXP || bins < 1 || (n_sd != 1 && n_sd != n) ||
      Rf_xlength(weight_s) != static_cast<R_xlen_t>(n) * bins ||
      !(Rf_isNull(limit_s) || (TYPEOF(limit_s) == REALSXP && Rf_length(limit_s) == 1))) {
    Rf_error("Invalid arguments to rm_selection_step.");
  }
  const double* mu = REAL(mu_s);
  const double* sd = REAL(sd_s);
  const double* edges = REAL(edges_s);
  const double* weight = REAL(weight_s);
  const bool has_limit = !Rf_isNull(limit_s);
  const double limit = has_limit ? REAL(limit_s)[0] : 0.0;
  const bool mass_only = Rf_asLogical(mass_only_s) == TRUE;
  SEXP out_s = PROTECT(Rf_allocMatrix(REALSXP, n, mass_only ? 1 : 5));
  double* out = REAL(out_s);
  for (int i = 0; i < n; ++i) {
    if ((i & 4095) == 4095) R_CheckUserInterrupt();
    const double s = sd[n_sd == 1 ? 0 : i];
    double mass = R_NegInf, lower = R_NegInf, upper = R_NegInf;
    const bool done = step_masses(mu[i], s, edges, weight + i, n, bins, has_limit && !mass_only, limit, mass, lower, upper);
    const LogTails z(!done && has_limit ? (limit - mu[i]) / s : 0.0);
    LogTails hi(done ? 0.0 : (edges[0] - mu[i]) / s);
    for (int j = 0; !done && j < bins; ++j) {
      const LogTails lo((edges[j + 1] - mu[i]) / s);
      const double log_w = std::log(weight[i + static_cast<R_xlen_t>(j) * n]);
      const double bin = log_w + log_interval_mass(lo, hi);
      mass = log_add(mass, bin);
      if (has_limit && !mass_only) {
        // Only the bin that contains the limit needs its two parts.
        if (z.x >= hi.x) {
          lower = log_add(lower, bin);
        } else if (z.x <= lo.x) {
          upper = log_add(upper, bin);
        } else {
          lower = log_add(lower, log_w + log_interval_mass(lo, z));
          upper = log_add(upper, log_w + log_interval_mass(z, hi));
        }
      }
      hi = lo;
    }
    out[i] = mass;
    if (mass_only) continue;
    // Adjacent interval endpoints cancel except for changes in weight.
    double first = 0.0, second = 0.0;
    for (int j = 0; j + 1 < bins; ++j) {
      const double change = weight[i + static_cast<R_xlen_t>(j) * n] -
        weight[i + static_cast<R_xlen_t>(j + 1) * n];
      if (change == 0.0) continue;
      const double x = (edges[j + 1] - mu[i]) / s;
      const double delta = std::copysign(
        std::exp(std::log(std::fabs(change)) - 0.5 * (x * x + kLog2Pi) - mass), change);
      first += delta;
      second += x * delta;
    }
    out[i + static_cast<R_xlen_t>(n)] = mu[i] + s * first;
    out[i + static_cast<R_xlen_t>(2) * n] = s * s * (1.0 + second - first * first);
    out[i + static_cast<R_xlen_t>(3) * n] = lower;
    out[i + static_cast<R_xlen_t>(4) * n] = upper;
  }
  UNPROTECT(1);
  return out_s;
}

namespace {

// Sum of log |R_jj| over the last columns of a Householder QR of the N x p
// column-major matrix A (overwritten). A column whose residual norm falls to
// 1e-12 of its original norm has lost its rank, as in stats::qr().
// See `rm_mv_vif()` for the model and derivation.
inline double log_residual_volume(double* A, int N, int p, int first) {
  double out = 0.0;
  for (int j = 0; j < p; ++j) {
    double* a = A + static_cast<std::size_t>(j) * N;
    double full = 0.0;
    for (int r = 0; r < N; ++r) full += a[r] * a[r];
    for (int c = 0; c < j; ++c) {
      const double* v = A + static_cast<std::size_t>(c) * N;
      double dot = 0.0;
      for (int r = c; r < N; ++r) dot += v[r] * a[r];
      for (int r = c; r < N; ++r) a[r] -= dot * v[r];
    }
    double rest = 0.0;
    for (int r = j; r < N; ++r) rest += a[r] * a[r];
    if (!std::isfinite(rest) || rest <= 1e-24 * full) return R_NaN;
    const double norm = std::sqrt(rest);
    if (j >= first) out += std::log(norm);
    // Unit reflector scaled so that H = I - v v'.
    a[j] += std::copysign(norm, a[j]);
    const double scale = 1.0 / std::sqrt(norm * std::fabs(a[j]));
    for (int r = j; r < N; ++r) a[r] *= scale;
  }
  return out;
}

}  // namespace

// ---------------------------------------------------------------------------
// Fox's generalized VIF of each planned term for the design whitened by the
// marginal covariance of each draw.
// ---------------------------------------------------------------------------
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Draw-specific generalized variance inflation
//'
//' Computes the determinant ratio for each term in the GLS design.
//'
//' @section Model and estimand of draw-specific generalized variance inflation:
//' Given the fitting covariance \eqn{M} from `.marginal_inputs()` as in
//' `rm_mv_gls_geometry()` and the design for this model member,
//' whiten the selected term to \eqn{T}. For the whitened intercept span
//' \eqn{I} and all other columns' span \eqn{N}, let \eqn{\Pi_B} project
//' onto span \eqn{B}. `.vif_draws()` requests
//' \eqn{|G_I|/|G_N|}, where \eqn{G_B=T^\top(1-\Pi_B)T}.
//'
//' @section Derivation:
//' 1. Solve \eqn{LZ=X} with \eqn{LL^\top=M}. Projecting out the nuisance
//'    columns leaves information \eqn{G_B} for the term. Inversion gives
//'    the determinant ratio for its coefficient covariance.
//' 2. Put the nuisance columns first in `A`. Householder QR in
//'    `log_residual_volume()` gives the log volume of the residual term as
//'    the sum of log diagonal magnitudes from `first` onward. Its double
//'    is \eqn{\log|G_B|} because the residual Gram matrix is a triangular
//'    cross-product.
//' 3. Return \eqn{\exp(2(\mathrm{own}-\mathrm{rest}))} per draw and term.
//'
//' @section What must not change:
//' Use the supplied column plan. The caller handles aliased terms,
//' adjusted roots and posterior averaging separately.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-influence.R`
//' @noRd
extern "C" SEXP rm_mv_vif(SEXP V_s, SEXP kernels_s, SEXP weights_s, SEXP tau_s, SEXP owner_s,
                          SEXP part_s, SEXP design_s, SEXP row_idx_s, SEXP plan_s) {
  if (TYPEOF(design_s) != REALSXP || !Rf_isMatrix(design_s) || TYPEOF(row_idx_s) != INTSXP ||
      TYPEOF(plan_s) != VECSXP) Rf_error("Invalid arguments to rm_mv_vif.");
  const int N = Rf_nrows(design_s);
  const int p = Rf_ncols(design_s);
  const int terms = Rf_length(plan_s);
  const int n_idx = Rf_length(row_idx_s);
  const int* idx = INTEGER(row_idx_s);
  for (int t = 0; t < terms; ++t) {
    SEXP term = VECTOR_ELT(plan_s, t);
    if (TYPEOF(term) != VECSXP || Rf_length(term) != 3) Rf_error("Invalid term in rm_mv_vif.");
    for (int s = 0; s < 3; ++s) {
      SEXP cols = VECTOR_ELT(term, s);
      if (TYPEOF(cols) != INTSXP) Rf_error("Invalid term in rm_mv_vif.");
      for (int c = 0; c < Rf_length(cols); ++c) {
        if (INTEGER(cols)[c] < 1 || INTEGER(cols)[c] > p) Rf_error("Invalid term in rm_mv_vif.");
      }
    }
    for (int s = 1; s < 3; ++s) {
      if (Rf_length(VECTOR_ELT(term, 0)) + Rf_length(VECTOR_ELT(term, s)) > p) Rf_error("Invalid term in rm_mv_vif.");
    }
  }
  const int n_total = Rf_nrows(weights_s);
  for (int ii = 0; ii < n_idx; ++ii) {
    if (idx[ii] < 1 || idx[ii] > n_total) Rf_error("Draw index out of bounds in rm_mv_vif.");
  }
  const MvInputs mv = parse_mv_inputs(n_total, N, V_s, kernels_s, weights_s, tau_s, owner_s);
  const std::vector<BlockSlice> blocks = slice_blocks(mv, part_s);
  int max_k = 1;
  for (const auto& sl : blocks) max_k = std::max(max_k, sl.k);
  const std::size_t square = static_cast<std::size_t>(max_k) * max_k;
  std::vector<double> M(square), L(square), Linv(square), Q(square), tau_buf(max_k);
  std::vector<double> Z(static_cast<std::size_t>(N) * p), A(static_cast<std::size_t>(N) * p);
  const double* X = REAL(design_s);

  // Volume of the term's columns after removing the columns in `base`.
  auto volume = [&](SEXP base, SEXP selected) {
    const int b = Rf_length(base), q = Rf_length(selected);
    for (int c = 0; c < b + q; ++c) {
      const int from = (c < b ? INTEGER(base)[c] : INTEGER(selected)[c - b]) - 1;
      std::copy_n(Z.data() + static_cast<std::size_t>(from) * N, N,
                  A.data() + static_cast<std::size_t>(c) * N);
    }
    return b + q > N ? R_NaN : log_residual_volume(A.data(), N, b + q, b);
  };

  SEXP out_s = PROTECT(Rf_allocMatrix(REALSXP, n_idx, terms));
  double* out = REAL(out_s);
  for (int ii = 0; ii < n_idx; ++ii) {
    if ((ii & 255) == 0) R_CheckUserInterrupt();
    const int i = idx[ii] - 1;
    for (const auto& sl : blocks) {
      const int k = sl.k;
      assemble_block_cov(mv, sl, i, true, M.data(), tau_buf.data());
      const double rc = chol_lower(M.data(), L.data(), k)
        ? block_rcond1(M.data(), L.data(), Linv.data(), Q.data(), k) : 0.0;
      if (!std::isfinite(rc) || rc <= 2e-10) {
        UNPROTECT(1);
        return make_err_list("precision", i + 1, rc);
      }
      for (int col = 0; col < p; ++col) {
        const double* x = X + static_cast<std::size_t>(col) * N;
        double* z = Z.data() + static_cast<std::size_t>(col) * N;
        for (int r = 0; r < k; ++r) {
          double s = x[sl.rows[r]];
          for (int c = 0; c < r; ++c) s -= L[r * k + c] * z[sl.rows[c]];
          z[sl.rows[r]] = s / L[r * k + r];
        }
      }
    }
    for (int t = 0; t < terms; ++t) {
      SEXP term = VECTOR_ELT(plan_s, t);
      const double own = volume(VECTOR_ELT(term, 1), VECTOR_ELT(term, 0));
      const double rest = volume(VECTOR_ELT(term, 2), VECTOR_ELT(term, 0));
      if (!std::isfinite(own) || !std::isfinite(rest)) {
        UNPROTECT(1);
        return make_err_list("rank", i + 1, 0.0);
      }
      out[ii + static_cast<std::size_t>(t) * n_idx] = std::exp(2.0 * (own - rest));
    }
  }
  UNPROTECT(1);
  return out_s;
}

// The logarithm of the factor h of the prior h / tau per draw (jeffreys.h),
// with the covariance of the random effects from the kernels and their weights
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' The multivariate Jeffreys replay factor
//'
//' Evaluates the prior correction for known sampling covariance.
//'
//' @section Model and estimand of the multivariate Jeffreys replay factor:
//' For each draw in `.jeffreys_factor()` return \eqn{\log h} in the
//' conditional Gaussian scale prior \eqn{h/t} of `JeffreysCov::logDensity()`.
//'
//' @section Derivation:
//' 1. `assemble_block_cov()` without sampling produces \eqn{T} including
//'    the scale. With \eqn{M=V+T}, `jeffreys::dense()` at one therefore
//'    gives each block's \eqn{\operatorname{tr}[(M^{-1}T)^2]}.
//' 2. Sum across blocks and use `jeffreys::log_density()` at one to return
//'    \eqn{\tfrac12\log(\mathrm{trace}/r)} with the draw's rank `rank_s`.
//'
//' @section What must not change:
//' The reciprocal scale is already accounted for. Use the pre-selection
//' covariance and the rank of the current allocation.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-jeffreys.R`
//' @noRd
extern "C" SEXP rm_jeffreys_cov(SEXP V_s, SEXP kernels_s, SEXP weights_s, SEXP tau_s, SEXP part_s, SEXP rank_s) {
  const int n = Rf_nrows(tau_s), N = Rf_ncols(tau_s);
  const MvInputs mv = parse_mv_inputs(n, N, V_s, kernels_s, weights_s, tau_s, R_NilValue);
  const std::vector<BlockSlice> blocks = slice_blocks(mv, part_s);
  if (Rf_length(rank_s) != n) Rf_error("Invalid rank in rm_jeffreys_cov.");
  SEXP out = PROTECT(Rf_allocVector(REALSXP, n));
  {
    std::vector<double> T, tau, work, trace(n, 0.0);
    for (const auto& sl : blocks) {
      const std::size_t kk = static_cast<std::size_t>(sl.k) * sl.k;
      T.assign(kk, 0.0);
      tau.assign(sl.k, 0.0);
      for (int i = 0; i < n; ++i) {
        if ((i & 1023) == 0) R_CheckUserInterrupt();
        assemble_block_cov(mv, sl, i, false, T.data(), tau.data());
        trace[i] += jeffreys::dense(1.0, sl.Vb.data(), T.data(), sl.k, work);
      }
    }
    for (int i = 0; i < n; ++i) REAL(out)[i] = jeffreys::log_density(1.0, trace[i], REAL(rank_s)[i]);
  }
  UNPROTECT(1);
  return out;
}
