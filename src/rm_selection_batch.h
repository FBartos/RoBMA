#ifndef ROBMA_SELECTION_BATCH_HPP
#define ROBMA_SELECTION_BATCH_HPP

#include <BayesTools_cpp20.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>
#include <vector>

namespace rm {

// MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
// BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
// same quantities.
//' Gaussian deviations for retained random sources
//'
//' Maps stored or fresh standard normals to the context used by `.selection_frame()`.
//'
//' @section Model and estimand of a retained source:
//' For one draw let \eqn{K_j} be the basis matrices, \eqn{w_j} their
//' coefficients and \eqn{D} the diagonal matrix of physical scales.
//' The source has population law \eqn{N(0,D(\sum_j w_j K_j)D)}.
//' Reconstruct its realization for the supplied innovation \eqn{z}.
//'
//' @section Derivation:
//' 1. Form `shape` \eqn{=\sum_j w_j K_j}. Pass it to BayesTools
//'    `bt::cholesky_lower()` with singular support allowed for
//'    \eqn{LL^\top=\mathrm{shape}}.
//' 2. Return \eqn{DLz}. For \eqn{z\sim N(0,I)} its covariance is
//'    \eqn{DLL^\top D}. With fitted innovations use the same triangular
//'    factor and coordinate order as in fitting.
//'
//' @section What must not change:
//' Apply both scale factors in the covariance and preserve zero directions.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' `tests/testthat/test-maths-m3.R` and `tests/testthat/test-maths-m3-coordinates.R`.
//'
//' @param k Block dimension.
//' @param kernels,weights Basis matrices and coefficients per draw.
//' @param scales,innovations Scale and standard normal rows.
//' @param out Destination for deviations.
//' @return Writes a deviation vector per draw.
//' @noRd
inline void reconstruct_retained_block_batch(
    int k,
    const std::vector<const double*>& kernels,
    const bt::MatConst& weights,
    const bt::MatConst& scales,
    const bt::MatConst& innovations,
    bt::MatMut& out) {
  const std::int64_t n = weights.nrow;
  const std::size_t M = kernels.size();
  if (k < 1 || weights.ncol != static_cast<std::int64_t>(M) ||
      scales.nrow != n || scales.ncol != k ||
      innovations.nrow != n || innovations.ncol != k ||
      out.nrow != n || out.ncol != k) {
    throw bt::Error(BT_ERR_DIMENSION_MISMATCH, "Mismatched retained block reconstruction dimensions.");
  }

  std::vector<double> shape(static_cast<std::size_t>(k * k));
  std::vector<double> L(static_cast<std::size_t>(k * k));
  bt_matrix_view_v1 sv{shape.data(), k, k, k};
  bt_matrix_mut_v1 lv{L.data(), k, k, k};
  bt::MatConst sm(sv);
  bt::MatMut lm(lv);

  for (std::int64_t i = 0; i < n; ++i) {
    std::fill(shape.begin(), shape.end(), 0.0);
    for (std::size_t m = 0; m < M; ++m) {
      const double w = weights(i, static_cast<std::int64_t>(m));
      if (w == 0.0) continue;
      const double* km = kernels[m];
      for (int idx = 0; idx < k * k; ++idx) shape[static_cast<std::size_t>(idx)] += w * km[idx];
    }
    bt::cholesky_lower(sm, true, lm);
    for (int r = 0; r < k; ++r) {
      double acc = 0.0;
      for (int c = 0; c <= r; ++c) acc += lm(r, c) * innovations(i, c);
      out(i, r) = acc * scales(i, r);
    }
  }
}

// MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
// BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
// same quantities.
//' Reconstructing the sampling error in a selected block
//'
//' Used by `.selection_frame()` to evaluate publication probabilities at retained errors.
//'
//' @section Model and estimand of the Gaussian sampling context:
//' Before selection, \eqn{Y=\mu+e+u} with independent \eqn{e\sim N(0,V)}
//' and \eqn{u\sim N(0,G)}. For a fresh context draw the error from its
//' population law. For observed data reconstruct the Gaussian conditional
//' \eqn{e|Y=y} from the supplied innovations. The selection adjustment enters
//' the likelihood in `.selection_joint()`.
//'
//' @section Derivation:
//' 1. For each draw construct \eqn{G=\sum_j w_j D_j K_j D_j}, where
//'    `G_root_index` selects the diagonal scales \eqn{D_j}. Use BayesTools
//'    `bt::cholesky_lower()` on \eqn{V,G} with singular support allowed.
//'    Multiply the factors by the two innovation vectors for independent
//'    \eqn{e_0,u_0}. Fresh errors use only \eqn{e_0}.
//' 2. Write \eqn{M=V+G}, \eqn{B=VM^{-1}}. Since
//'    \eqn{\mathrm{Cov}(e_0-B(e_0+u_0),e_0+u_0)=V-BM=0},
//'    this Gaussian residual is independent of the sum. Replace the sum by
//'    \eqn{y-\mu} to obtain the conditional draw
//'    \deqn{e^*=e_0+V M^{-1}(y-\mu-e_0-u_0)\sim N(B(y-\mu),V-BV).}
//' 3. Factor `VG` with `bt::cholesky_lower()` requiring positive definiteness.
//'    Two triangular solves put \eqn{M^{-1}(y-\mu-e_0-u_0)} in `rhs`.
//'    Add the correction and set the candidate to \eqn{\mu+e^*}.
//'    Where \eqn{G_{ii}=0}, the candidate equals \eqn{y_i} exactly.
//'
//' @section What must not change:
//' Keep full sampling correlations. The two independent innovations describe the Gaussian base even when their fitted values carry information about publication.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' `maths/checks/selection-conditioning.wl`, `tests/testthat/test-maths-m3.R`
//' and `tests/testthat/test-maths-m3-coordinates.R`.
//'
//' @param m Block dimension.
//' @param V_part,y_part Sampling covariance and observations.
//' @param G_kernels,G_weights Integrated basis and draw coefficients.
//' @param G_roots,G_root_index Scale matrices and zero-based owner indices.
//' @param loc_part Base locations by draw.
//' @param eps1_part,eps2_part Sampling and effect innovations.
//' @param observed Reconstruct conditional errors when true.
//' @param e_out,candidate_out Output matrices.
//' @return Writes errors and shifted locations by draw.
//' @noRd
inline void reconstruct_sampling_block_batch(
    int m,
    const bt::MatConst& V_part,
    std::span<const double> y_part,
    const std::vector<const double*>& G_kernels,
    const bt::MatConst& G_weights,
    const std::vector<bt::MatConst>& G_roots,
    std::span<const int> G_root_index,
    const bt::MatConst& loc_part,
    const bt::MatConst& eps1_part,
    const bt::MatConst& eps2_part,
    bool observed,
    bt::MatMut& e_out,
    bt::MatMut& candidate_out) {
  const std::int64_t n = loc_part.nrow;
  const std::size_t C = G_kernels.size();
  if (m < 1 || V_part.nrow != m || V_part.ncol != m ||
      static_cast<int>(y_part.size()) != m ||
      G_weights.nrow != n || G_weights.ncol != static_cast<std::int64_t>(C) ||
      G_root_index.size() != C ||
      loc_part.ncol != m || eps1_part.nrow != n || eps1_part.ncol != m ||
      eps2_part.nrow != n || eps2_part.ncol != m ||
      e_out.nrow != n || e_out.ncol != m ||
      candidate_out.nrow != n || candidate_out.ncol != m) {
    throw bt::Error(BT_ERR_DIMENSION_MISMATCH, "Mismatched sampling reconstruction dimensions.");
  }

  std::vector<double> LV(static_cast<std::size_t>(m * m));
  bt_matrix_mut_v1 lvv{LV.data(), m, m, m};
  bt::MatMut LVm(lvv);
  bt::cholesky_lower(V_part, true, LVm);

  std::vector<double> G(static_cast<std::size_t>(m * m));
  std::vector<double> VG(static_cast<std::size_t>(m * m));
  std::vector<double> LG(static_cast<std::size_t>(m * m));
  std::vector<double> LVG(static_cast<std::size_t>(m * m));
  std::vector<double> e(static_cast<std::size_t>(m));
  std::vector<double> u(static_cast<std::size_t>(m));
  std::vector<double> rhs(static_cast<std::size_t>(m));

  bt_matrix_view_v1 gv{G.data(), m, m, m};
  bt_matrix_view_v1 vgv{VG.data(), m, m, m};
  bt_matrix_mut_v1 lgv{LG.data(), m, m, m};
  bt_matrix_mut_v1 lvgv{LVG.data(), m, m, m};
  bt::MatConst Gm(gv), VGm(vgv);
  bt::MatMut LGm(lgv), LVGm(lvgv);

  for (std::int64_t i = 0; i < n; ++i) {
    for (int r = 0; r < m; ++r) {
      double acc = 0.0;
      for (int c = 0; c <= r; ++c) acc += LVm(r, c) * eps1_part(i, c);
      e[static_cast<std::size_t>(r)] = acc;
    }
    if (observed) {
      std::fill(G.begin(), G.end(), 0.0);
      for (std::size_t col = 0; col < C; ++col) {
        const double w = G_weights(i, static_cast<std::int64_t>(col));
        if (w == 0.0) continue;
        const auto& root = G_roots[static_cast<std::size_t>(G_root_index[col])];
        const double* ker = G_kernels[col];
        for (int c = 0; c < m; ++c) {
          const double sdc = root(i, c);
          for (int r = 0; r < m; ++r) {
            G[static_cast<std::size_t>(c * m + r)] += w * root(i, r) * sdc * ker[c * m + r];
          }
        }
      }
      bt::cholesky_lower(Gm, true, LGm);
      for (int r = 0; r < m; ++r) {
        double acc = 0.0;
        for (int c = 0; c <= r; ++c) acc += LGm(r, c) * eps2_part(i, c);
        u[static_cast<std::size_t>(r)] = acc;
      }
      for (int c = 0; c < m; ++c) {
        for (int r = 0; r < m; ++r) {
          VG[static_cast<std::size_t>(c * m + r)] = V_part(r, c) + G[static_cast<std::size_t>(c * m + r)];
        }
      }
      bt::cholesky_lower(VGm, false, LVGm);
      for (int r = 0; r < m; ++r) {
        rhs[static_cast<std::size_t>(r)] = y_part[static_cast<std::size_t>(r)] -
                                           loc_part(i, r) - e[static_cast<std::size_t>(r)] - u[static_cast<std::size_t>(r)];
      }
      for (int r = 0; r < m; ++r) {
        double v = rhs[static_cast<std::size_t>(r)];
        for (int c = 0; c < r; ++c) v -= LVGm(r, c) * rhs[static_cast<std::size_t>(c)];
        rhs[static_cast<std::size_t>(r)] = v / LVGm(r, r);
      }
      for (int r = m - 1; r >= 0; --r) {
        double v = rhs[static_cast<std::size_t>(r)];
        for (int c = r + 1; c < m; ++c) v -= LVGm(c, r) * rhs[static_cast<std::size_t>(c)];
        rhs[static_cast<std::size_t>(r)] = v / LVGm(r, r);
      }
      for (int r = 0; r < m; ++r) {
        if (G[static_cast<std::size_t>(r * m + r)] == 0.0) {
          e[static_cast<std::size_t>(r)] = y_part[static_cast<std::size_t>(r)] - loc_part(i, r);
          candidate_out(i, r) = y_part[static_cast<std::size_t>(r)];
        } else {
          double shift = 0.0;
          for (int c = 0; c < m; ++c) shift += V_part(r, c) * rhs[static_cast<std::size_t>(c)];
          e[static_cast<std::size_t>(r)] += shift;
          candidate_out(i, r) = loc_part(i, r) + e[static_cast<std::size_t>(r)];
        }
        e_out(i, r) = e[static_cast<std::size_t>(r)];
      }
    } else {
      for (int r = 0; r < m; ++r) {
        e_out(i, r) = e[static_cast<std::size_t>(r)];
        candidate_out(i, r) = loc_part(i, r) + e[static_cast<std::size_t>(r)];
      }
    }
  }
}

}  // namespace rm

#endif  // ROBMA_SELECTION_BATCH_HPP
