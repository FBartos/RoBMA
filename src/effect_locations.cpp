// Locations of estimates at values of their random effects
#include <R.h>
#include <Rinternals.h>

// Locations of the rows at effects `z`, which has one row for each element of `draw`. `loadings` has draws by rows by effects,
// and `used` marks the effects with loadings of a row at any draw.
extern "C" SEXP rm_effect_locations(SEXP base, SEXP loadings, SEXP used, SEXP draw, SEXP z) {
  const int n = Rf_nrows(z), r = Rf_ncols(z), N = Rf_nrows(base), k = Rf_ncols(base);
  if (!Rf_isReal(base) || !Rf_isReal(loadings) || !Rf_isLogical(used) || !Rf_isInteger(draw) || !Rf_isReal(z) || Rf_length(draw) != n ||
      Rf_nrows(used) != k || Rf_ncols(used) != r || XLENGTH(loadings) != static_cast<R_xlen_t>(N) * k * r) {
    Rf_error("Invalid effect location input.");
  }
  const int* d = INTEGER(draw);
  bool all = n == N;
  for (int i = 0; i < n; ++i) {
    if (d[i] == NA_INTEGER || d[i] < 1 || d[i] > N) Rf_error("Invalid effect location input.");
    all = all && d[i] == i + 1;
  }
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, n, k));
  for (int j = 0; j < k; ++j) {
    double* x = REAL(out) + static_cast<R_xlen_t>(n) * j;
    const double* b = REAL(base) + static_cast<R_xlen_t>(N) * j;
    for (int i = 0; i < n; ++i) x[i] = b[d[i] - 1];
    for (int l = 0; l < r; ++l) {
      if (!LOGICAL(used)[j + static_cast<R_xlen_t>(k) * l]) continue;
      const double* m = REAL(loadings) + static_cast<R_xlen_t>(N) * (j + static_cast<R_xlen_t>(k) * l);
      const double* u = REAL(z) + static_cast<R_xlen_t>(n) * l;
      if (all) for (int i = 0; i < n; ++i) x[i] += m[i] * u[i];
      else for (int i = 0; i < n; ++i) x[i] += m[d[i] - 1] * u[i];
    }
  }
  UNPROTECT(1);
  return out;
}
