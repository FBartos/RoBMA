// Directions of the random effects of deleted estimates
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#include <BayesTools_cpp20.hpp>
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

namespace {
constexpr double eps = std::numeric_limits<double>::epsilon();
}

// See `.effect_scores()` in R for the model and derivation. Orthonormal directions of the independent effects that change the deleted rows, as an array of
// draws x effects x directions with zeros after the rank of a draw. Each source has the design `raw` (rows x coefficients of latent levels, by
// coefficient and then level), the roots `root` (draws x rows), and `change` (draws x coefficients x innovations), the change of a coefficient
// with an innovation. `rounding` bounds the rounding errors of the designs.
extern "C" SEXP rm_effect_basis(SEXP raw, SEXP root, SEXP change, SEXP rounding) {
  const int S = Rf_length(raw);
  if (TYPEOF(raw) != VECSXP || TYPEOF(root) != VECSXP || TYPEOF(change) != VECSXP || !S || Rf_length(root) != S || Rf_length(change) != S ||
      TYPEOF(rounding) != VECSXP || Rf_length(rounding) != S) {
    Rf_error("Invalid effect basis input.");
  }
  const int d = Rf_nrows(VECTOR_ELT(raw, 0)), n = Rf_nrows(VECTOR_ELT(root, 0));
  std::vector<int> first(S + 1, 0), size(S), levels(S);
  for (int s = 0; s < S; ++s) {
    SEXP x = VECTOR_ELT(raw, s), r = VECTOR_ELT(root, s), b = VECTOR_ELT(change, s), dim = Rf_getAttrib(b, R_DimSymbol);
    SEXP lost = VECTOR_ELT(rounding, s);
    if (!Rf_isReal(lost) || Rf_nrows(lost) != d || XLENGTH(lost) != XLENGTH(x) || !Rf_isReal(x) || !Rf_isReal(r) || !Rf_isReal(b) || Rf_nrows(x) != d || Rf_nrows(r) != n || Rf_ncols(r) != d || Rf_length(dim) != 3 || INTEGER(dim)[0] != n ||
        INTEGER(dim)[1] != INTEGER(dim)[2] || !INTEGER(dim)[1] || Rf_ncols(x) % INTEGER(dim)[1]) {
      Rf_error("Invalid effect basis input.");
    }
    size[s] = INTEGER(dim)[1];
    levels[s] = Rf_ncols(x) / size[s];
    first[s + 1] = first[s] + Rf_ncols(x);
  }
  const int k = first[S], most = std::min(d, k);
  SEXP out = PROTECT(Rf_alloc3DArray(REALSXP, n, k, most));
  double* result = REAL(out);
  std::fill(result, result + XLENGTH(out), 0.);
  {
    std::vector<double> design(static_cast<size_t>(d) * k), unsure(static_cast<size_t>(d) * k), a, error, last_factor, factor(static_cast<size_t>(d) * S), scale(S), basis(static_cast<size_t>(most) * k), v(k);
    std::vector<char> active(k), last_active;
    for (int s = 0; s < S; ++s) for (int q = first[s]; q < first[s + 1]; ++q) {
      const double* x = REAL(VECTOR_ELT(raw, s)) + static_cast<size_t>(q - first[s]) * d;
      const double* e = REAL(VECTOR_ELT(rounding, s)) + static_cast<size_t>(q - first[s]) * d;
      for (int j = 0; j < d; ++j) {
        design[j * static_cast<size_t>(k) + q] = x[j];
        unsure[j * static_cast<size_t>(k) + q] = e[j];
      }
    }
    int rank = 0;
    for (int i = 0; i < n; ++i) {
      auto at = [&](const int s, const int j) { return REAL(VECTOR_ELT(root, s))[i + static_cast<size_t>(n) * j]; };
      auto slope = [&](const int s, const int c, const int h) { return REAL(VECTOR_ELT(change, s))[i + static_cast<size_t>(n) * (c + static_cast<size_t>(size[s]) * h)]; };
      // A common factor of a row changes no direction. Write the root of a row as such a factor times a scale of the source.
      std::vector<double> common(d, 0.);
      for (int j = 0; j < d; ++j) for (int s = 0; s < S; ++s) common[j] = std::max(common[j], at(s, j));
      int reference = 0;
      while (reference < d && common[reference] == 0.) ++reference;
      if (reference == d) continue;
      for (int s = 0; s < S; ++s) {
        scale[s] = at(s, reference) > 0. ? at(s, reference) / common[reference] : 1.;
        for (int j = 0; j < d; ++j) {
          const double f = common[j] > 0. ? at(s, j) / common[j] / scale[s] : 0.;
          factor[s * static_cast<size_t>(d) + j] = std::fabs(f - 1.) <= 8. * eps ? 1. : f;
        }
        for (int c = 0; c < size[s]; ++c) {
          bool any = false;
          for (int h = 0; h < size[s]; ++h) any = any || slope(s, c, h) != 0.;
          for (int l = 0; l < levels[s]; ++l) active[first[s] + c * levels[s] + l] = any;
        }
      }
      if (factor != last_factor || active != last_active) {
        a.assign(static_cast<size_t>(d) * k, 0.);
        error.assign(static_cast<size_t>(d) * k, 0.);
        for (int s = 0; s < S; ++s) for (int q = first[s]; q < first[s + 1]; ++q) if (active[q]) for (int j = 0; j < d; ++j) {
          const size_t cell = j * static_cast<size_t>(k) + q;
          const double f = factor[s * static_cast<size_t>(d) + j];
          a[cell] = design[cell] * f;
          error[cell] = unsure[cell] * f + (f != 1. ? 8. * eps * std::fabs(a[cell]) : 0.);
        }
        rank = bt::echelon_rows(a, error, d, k);
        last_factor = factor;
        last_active = active;
      }
      int kept = 0;
      for (int r = 0; r < rank; ++r) {
        std::fill(v.begin(), v.end(), 0.);
        for (int s = 0; s < S; ++s) for (int h = 0; h < size[s]; ++h) for (int l = 0; l < levels[s]; ++l) {
          double x = 0.;
          for (int c = 0; c < size[s]; ++c) x += a[r * static_cast<size_t>(k) + first[s] + c * levels[s] + l] * slope(s, c, h);
          v[first[s] + h * levels[s] + l] = x * scale[s];
        }
        // The rows are independent. Only a singular covariance of the coefficients makes their effects dependent.
        if (!bt::append_orthonormal(basis, kept, v, k)) continue;
        for (int q = 0; q < k; ++q) result[i + static_cast<size_t>(n) * (q + static_cast<size_t>(k) * kept)] = basis[kept * static_cast<size_t>(k) + q];
        ++kept;
      }
    }
  }
  UNPROTECT(1);
  return out;
}
