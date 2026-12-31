// The Jeffreys prior of the heterogeneity SD t in the marginal normal model
//   y ~ N(X b, M),  M = V + T,  T = t^2 S,
// given all other parameters of S. The Fisher information about t is
//   I(t) = tr[(M^-1 dM/dt)^2] / 2 = 2 tr[(M^-1 T)^2] / t^2
// for any mean, and it is orthogonal to b. The density is written as
//   sqrt(I(t)) / sqrt(2 r) = h / t,  h^2 = tr[(M^-1 T)^2] / r,
// with the rank r of S. h goes to one for a large t, whatever the values of
// the other parameters, so that the prior has the same constant for all of them.
#pragma once
#include <cmath>
#include <limits>
#include <vector>

namespace jeffreys {

// tr[(M^-1 T)^2] for independent groups with V = diag(v) and
// T = t^2 (diag((1 - share) a) + share sqrt(a) sqrt(a)' within groups).
// Every term of the sum is nonnegative. 'group' holds 1, ..., G.
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Information from independent clusters
//'
//' Evaluates the trace using one pass through the rows and one through the groups.
//'
//' @section Model and estimand of the clustered Jeffreys trace:
//' Within a group let \eqn{y \sim N(X\beta,M)}, with sampling covariance
//' \eqn{V=\mathrm{diag}(v_i)}, squared relative SDs `a` and between share
//' \eqn{\rho} (`share`). For SD `t` the random covariance is
//' \deqn{T=\mathrm{diag}(t^2(1-\rho)a_i)+ll^\top,\qquad l_i=t\sqrt{\rho a_i},\qquad M=V+T.}
//' Sum \eqn{\mathrm{tr}[(M^{-1}T)^2]} over independent groups for `jeffreys::log_density()`.
//'
//' @section Derivation:
//' 1. At zero share the diagonal ratios `w` are \eqn{t^2a_i/(v_i+t^2a_i)}.
//'    Otherwise put \eqn{D=M-ll^\top}, \eqn{u=D^{-1}l}, \eqn{d=1+l^\top u}
//'    (`1 + q[g]`). Multiplication verifies \eqn{M^{-1}=D^{-1}-uu^\top/d}.
//' 2. Write \eqn{M^{-1}T=I-M^{-1}V=W+uu^\top V/d}, where
//'    \eqn{W_{ii}=1-v_i/D_{ii}} (`w`) and \eqn{W} is diagonal.
//'    `uz` is \eqn{u_i^2 v_i} before division by `d`.
//' 3. Taking the trace of the square gives
//' \deqn{\sum_i W_{ii}^2 + 2(u^\top VWu)/d + (u^\top Vu)^2/d^2.}
//' The last two numerators use `cross[g]` and `square[g]` respectively.
//'
//' @section What must not change:
//' Square the group sum in the last term. At unit share only this term remains.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' `maths/checks/jeffreys.wl` and `tests/testthat/test-maths-declared-priors.R`.
//' @noRd
inline double clustered(double t, const double* v, const double* a, double share,
                        const double* group, int n, int groups) {
  const double t2 = t * t;
  double total = 0.0;
  if (share == 0.0 || groups == 0) {
    for (int i = 0; i < n; ++i) {
      const double w = t2 * a[i] / (v[i] + t2 * a[i]);
      total += w * w;
    }
    return total;
  }
  // M^-1 T = diag(w) + u z' in a group, with the loadings l = t sqrt(share a),
  // D = v + t^2 (1 - share) a, w = 1 - v / D, u = l / D and z = u v / (1 + l'u)
  std::vector<double> q(groups, 0.0), cross(groups, 0.0), square(groups, 0.0);
  for (int i = 0; i < n; ++i) {
    const int g = static_cast<int>(group[i]) - 1;
    const double within = t2 * (1.0 - share) * a[i], D = v[i] + within;
    const double l2 = t2 * share * a[i], w = within / D, uz = l2 / D * (v[i] / D);
    total += w * w;
    q[g] += l2 / D;
    cross[g] += w * uz;
    square[g] += uz;
  }
  for (int g = 0; g < groups; ++g) {
    const double d = 1.0 + q[g];
    total += 2.0 * cross[g] / d + square[g] / d * (square[g] / d);
  }
  return total;
}

// The same for one block of dense matrices: S in the lower triangle of 'S'
// and V in 'V', both m by m. Returns NaN if M is not positive definite.
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Information from a correlated block
//'
//' Uses two triangular solves to evaluate the contribution of a covariance block.
//'
//' @section Model and estimand of the dense Jeffreys trace:
//' For \eqn{y \sim N(X\beta,M)} with known sampling covariance `V` and
//' random covariance \eqn{T=t^2 S}, return \eqn{\mathrm{tr}[(M^{-1}T)^2]}
//' for this block of \eqn{M=V+T}, holding `S` fixed.
//'
//' @section Derivation:
//' 1. Solve \eqn{M=LL^\top} by columns. Subtract the preceding column
//'    products from each lower entry, then take the diagonal square root
//'    or divide the remainder by \eqn{L_{jj}}. A nonpositive pivot gives NaN.
//' 2. Solve \eqn{LB=T} by columns, then overwrite `B` by solving
//'    \eqn{B_{\mathrm{new}}L^\top=B_{\mathrm{old}}} by rows.
//' 3. The result \eqn{B=L^{-1}TL^{-\top}=L^\top(M^{-1}T)L^{-\top}}
//'    is symmetric and similar to \eqn{M^{-1}T}. Hence `total` is
//' \deqn{\mathrm{tr}[(M^{-1}T)^2]=\mathrm{tr}(B^2)=\sum_{ij} B_{ij}^2.}
//'
//' @section What must not change:
//' Both triangles of `B` contribute. Only `M` must be positive definite.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' `maths/checks/jeffreys.wl` and `tests/testthat/test-maths-declared-priors.R`.
//' @noRd
inline double dense(double t, const double* V, const double* S, int m, std::vector<double>& work) {
  const double t2 = t * t;
  work.assign(2 * static_cast<std::size_t>(m) * m, 0.0);
  double* L = work.data();
  double* B = L + static_cast<std::size_t>(m) * m;
  for (int j = 0; j < m; ++j) {
    for (int i = j; i < m; ++i) {
      double value = V[i + m * j] + t2 * S[i + m * j];
      for (int k = 0; k < j; ++k) value -= L[i + m * k] * L[j + m * k];
      if (i == j) {
        if (!(value > 0.0)) return std::numeric_limits<double>::quiet_NaN();
        L[i + m * j] = std::sqrt(value);
      } else L[i + m * j] = value / L[j + m * j];
    }
  }
  // B = L^-1 T, then L^-1 T L^-T, whose squared entries sum to the trace
  for (int j = 0; j < m; ++j) for (int i = 0; i < m; ++i) {
    double value = t2 * (i >= j ? S[i + m * j] : S[j + m * i]);
    for (int k = 0; k < i; ++k) value -= L[i + m * k] * B[k + m * j];
    B[i + m * j] = value / L[i + m * i];
  }
  double total = 0.0;
  for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) {
    double value = B[i + m * j];
    for (int k = 0; k < j; ++k) value -= L[j + m * k] * B[i + m * k];
    B[i + m * j] = value / L[j + m * j];
    total += B[i + m * j] * B[i + m * j];
  }
  return total;
}

// log(h / t)
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Conditional Jeffreys prior for the heterogeneity SD
//'
//' Combines the trace and rank on the log scale for fitting and posterior calculations.
//'
//' @section Model and estimand of the Jeffreys log density:
//' Before selection, \eqn{y\sim N(X\beta,M)}, with \eqn{M=V+T},
//' \eqn{T=t^2 S} and known sampling covariance `V`. Holding the mean,
//' relative scales, shares and correlations fixed, use the square root
//' of the Fisher information for \eqn{t>0}. Choose the constant so that
//' \eqn{t\,p(t)\to 1} at infinity. See `.jeffreys_factor()`.
//'
//' @section Derivation:
//' 1. For \eqn{e=y-X\beta} the log likelihood is
//' \deqn{\ell=-\tfrac12[n\log(2\pi)+\log|M|+e^\top M^{-1}e].}
//' With \eqn{M'=2T/t}, differentiating the determinant and inverse gives
//' \deqn{\ell'=(e^\top M^{-1}TM^{-1}e-\mathrm{tr}(M^{-1}T))/t.}
//' 2. Whiten \eqn{e} and diagonalize \eqn{M^{-1/2}TM^{-1/2}}. The score is
//'    \eqn{\sum_j \lambda_j(z_j^2-1)/t} for independent standard normals.
//'    Since \eqn{\mathrm{Var}(z_j^2)=2}, information is
//'    \eqn{2\sum_j\lambda_j^2/t^2=2\,\mathrm{tr}[(M^{-1}T)^2]/t^2}.
//' 3. Whiten instead by \eqn{V+S} and diagonalize the resulting `S`.
//'    Its eigenvalues \eqn{s_j} give \eqn{\lambda_j=t^2s_j/(1-s_j+t^2s_j)}.
//'    Exactly \eqn{r=\mathrm{rank}(S)} approach one. Divide the information
//'    square root by \eqn{\sqrt{2r}}. With `trace` summed over blocks,
//' \deqn{\log p(t)=\tfrac12\log(\mathrm{trace}/r)-\log t.}
//'
//' @section What must not change:
//' Use the current `rank`, including at a share boundary. The prior is improper.
//' With `t` set to one and scales already in `T`, this returns only \eqn{\log h}.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' `maths/checks/jeffreys.wl` and `tests/testthat/test-maths-declared-priors.R`.
//' @noRd
inline double log_density(double t, double trace, double rank) {
  return .5 * std::log(trace / rank) - std::log(t);
}

} // namespace jeffreys
