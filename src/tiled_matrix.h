#pragma once
// Dense symmetric matrices in tiles of 4 x 4, for the grouped normal likelihood.
// R's own BLAS is often the slow reference version, so these steps use portable
// vectors of two doubles instead. Rows are padded to a multiple of four.
#include <cmath>
#include <cstddef>
#include <cstring>
#include <vector>

namespace robma::tiled {

typedef double Pair __attribute__((vector_size(16)));

inline Pair load(const double* p) {
  Pair x;
  std::memcpy(&x, p, sizeof x);
  return x;
}

struct Matrix {
  std::size_t size = 0, panels = 0, stride = 0;
  std::vector<double> x;

  void reset(int n) {
    size = static_cast<std::size_t>(n);
    panels = (size + 3)/4;
    stride = 16*panels;
    x.assign(panels*stride, 0.0);
  }
  double* panel(std::size_t i) { return x.data() + i*stride; }
  const double* panel(std::size_t i) const { return x.data() + i*stride; }
  int width(std::size_t i) const { return static_cast<int>(size - 4*i < 4 ? size - 4*i : 4); }
  double& at(std::size_t i, std::size_t j) { return x[(i/4)*stride + 4*j + i % 4]; }
};

// out[r + 4c] = sum over k < n of a[r + 4k] b[c + 4k]
// See §cholesky()§ for the panel cross-product.
inline void product(std::size_t n, const double* a, const double* b, double* out) {
  Pair s[8] = {};
  Pair s0 = s[0], s1 = s[1], s2 = s[2], s3 = s[3], s4 = s[4], s5 = s[5], s6 = s[6], s7 = s[7];
  for (std::size_t k = 0; k < n; ++k, a += 4, b += 4) {
    const Pair low = load(a), high = load(a + 2);
    const Pair b0 = {b[0], b[0]}, b1 = {b[1], b[1]}, b2 = {b[2], b[2]}, b3 = {b[3], b[3]};
    s0 += low*b0; s1 += high*b0;
    s2 += low*b1; s3 += high*b1;
    s4 += low*b2; s5 += high*b2;
    s6 += low*b3; s7 += high*b3;
  }
  s[0] = s0; s[1] = s1; s[2] = s2; s[3] = s3; s[4] = s4; s[5] = s5; s[6] = s6; s[7] = s7;
  std::memcpy(out, s, sizeof s);
}

// t = t d'^-1 for a lower triangular tile d, given the inverses of its diagonal
// See §cholesky()§ for the off-diagonal update.
inline void solve_tile(const double* d, const double* inverse, double* t) {
  for (int half = 0; half < 4; half += 2) {
    Pair column[4];
    for (int c = 0; c < 4; ++c) {
      Pair value = load(t + half + 4*c);
      for (int k = 0; k < c; ++k) value -= column[k]*d[c + 4*k];
      column[c] = value*inverse[c];
      std::memcpy(t + half + 4*c, &column[c], sizeof value);
    }
  }
}

// Replaces the lower triangle by its Cholesky factor. Returns false if the
// matrix is not positive definite.
// MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
// BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
// same quantities.
//' Determinant and quadratic correction for grouped normals
//'
//' The grouped Gaussian likelihood uses `cholesky()` and `solve()` on
//' the smaller matrix left after eliminating independent groups.
//'
//' @section Model and estimand of the grouped correction:
//' For residual \eqn{r\sim N(0,A+SCS^\top)} let \eqn{C=FF^\top},
//' \eqn{U=SF}, \eqn{B=I+U^\top A^{-1}U} and \eqn{u=U^\top A^{-1}r}.
//' The target log density for \eqn{m} rows is
//' \deqn{-\tfrac12[m\log(2\pi)+\log|A|+\log|B|+r^\top A^{-1}r-u^\top B^{-1}u].}
//'
//' @section Derivation:
//' 1. In the latent representation \eqn{r\mid z\sim N(Uz,A)},
//'    \eqn{z\sim N(0,I)}, the terms involving \eqn{z} in the quadratic are
//'    \eqn{z^\top Bz-2z^\top u}. Completing the square subtracts
//'    \eqn{u^\top B^{-1}u} and integration gives \eqn{|B|^{-1/2}}.
//'    With invertible \eqn{C}, using group effects directly replaces
//'    \eqn{B,u} by \eqn{C^{-1}+S^\top A^{-1}S,S^\top A^{-1}r}
//'    and adds \eqn{\log|C|} to the log determinant.
//' 2. Write the input matrix as \eqn{LL^\top}. `product()` subtracts prior
//'    panels via the update \eqn{T_{ij}=B_{ij}-\sum_{k<j}L_{ik}L_{jk}^\top}.
//'    Factor \eqn{T_{jj}} by positive square roots and use `solve_tile()`
//'    for \eqn{L_{ij}=T_{ij}L_{jj}^{-\top}} below it.
//' 3. `logdet` sums \eqn{2\log L_{ii}}. Forward substitution in `solve()`
//'    overwrites `u` by \eqn{L^{-1}u} and returns its squared norm.
//'
//' @section What must not change:
//' Exclude padding from pivots and sums. A nonpositive pivot fails.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-mv-fastpaths.R`
//'
//' @param L Lower triangle of the input, replaced by its factor.
//' @param logdet Output log determinant.
//' @return Whether all pivots were positive.
//' @noRd
inline bool cholesky(Matrix& L, double& logdet) {
  logdet = 0.0;
  double s[16];
  for (std::size_t j = 0; j < L.panels; ++j) {
    const double* own = L.panel(j);
    const double* d = own + 16*j;
    double inverse[4];
    for (std::size_t i = j; i < L.panels; ++i) {
      double* t = L.panel(i) + 16*j;
      if (j > 0) {
        product(4*j, L.panel(i), own, s);
        for (int k = 0; k < 16; ++k) t[k] -= s[k];
      }
      if (i > j) {
        solve_tile(d, inverse, t);
        continue;
      }
      const int width = L.width(j);
      for (int c = 0; c < width; ++c) {
        for (int k = 0; k < c; ++k) for (int r = c; r < width; ++r) t[r + 4*c] -= t[r + 4*k]*t[c + 4*k];
        if (!(t[5*c] > 0.0)) return false;
        const double pivot = std::sqrt(t[5*c]);
        logdet += 2.0*std::log(pivot);
        inverse[c] = 1.0/pivot;
        t[5*c] = pivot;
        for (int r = 0; r < c; ++r) t[r + 4*c] = 0.0;
        for (int r = c + 1; r < width; ++r) t[r + 4*c] *= inverse[c];
      }
    }
  }
  return true;
}

// u = L^-1 u. Returns the sum of squares of the result.
// See §cholesky()§ for the squared norm used by the grouped likelihood.
inline double solve(const Matrix& L, double* u) {
  double total = 0.0;
  for (std::size_t i = 0; i < L.panels; ++i) {
    const double* a = L.panel(i);
    Pair s0 = {}, s1 = {}, s2 = {}, s3 = {};
    for (std::size_t k = 0; k < 4*i; k += 2) {
      const Pair b0 = {u[k], u[k]}, b1 = {u[k + 1], u[k + 1]};
      s0 += load(a + 4*k)*b0; s1 += load(a + 4*k + 2)*b0;
      s2 += load(a + 4*k + 4)*b1; s3 += load(a + 4*k + 6)*b1;
    }
    s0 += s2;
    s1 += s3;
    double s[4];
    std::memcpy(s, &s0, sizeof s0);
    std::memcpy(s + 2, &s1, sizeof s1);
    const double* d = a + 16*i;
    const int width = L.width(i);
    for (int c = 0; c < width; ++c) {
      double value = u[4*i + c] - s[c];
      for (int k = 0; k < c; ++k) value -= d[c + 4*k]*u[4*i + k];
      value /= d[5*c];
      u[4*i + c] = value;
      total += value*value;
    }
  }
  return total;
}

}  // namespace robma::tiled
