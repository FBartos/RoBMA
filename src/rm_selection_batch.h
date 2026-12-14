#ifndef ROBMA_SELECTION_BATCH_HPP
#define ROBMA_SELECTION_BATCH_HPP

#include <BayesTools_cpp20.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>
#include <vector>

namespace rm {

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
