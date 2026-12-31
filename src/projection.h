#ifndef ROBMA_PROJECTION_H
#define ROBMA_PROJECTION_H

#include "selection_event.h"
#include "hermite.h"

// Included by selection.cpp. The retained context is drawn from its prior
// once per quadrature node. All displayed outcomes and grid points use
// that context's complete publication normalizer. Conditional independence
// given a Gaussian factor then gives a weighted sum of scalar normal curves.
namespace rm::sel {
struct ProjectionRule {
  int n;
  const double (*table)[2];
};

struct Projection {
  const Event& event;
  const double *mean, *grid;
  int n, count;
  Vec load, residual;
  std::vector<int> bin;
  std::vector<Vec> roots;
  bool factor = false;
  bool is_nested = false;
  bool nested_scaled = false;
  double nested_parent = 0.0;
  Vec nested_cov, nested_unit, nested_extra, nested_res_sd;
  std::vector<int> nested_owner;
  std::vector<std::vector<int>> nested_groups;

  // See `Projection::run()` for the model and derivation.
  Projection(const Event& e, const double* m, const double* z, int size, const int* side)
    : event(e), mean(m), grid(z), n(e.n), count(size), load(n), residual(n), bin(count) {
    for (int j=0; j<count; ++j) {
      double score = event.sign * grid[j];
      while (bin[j]+1 < event.bins &&
             (score < event.cuts[bin[j]] ||
              (score == event.cuts[bin[j]] &&
               (side[j] != 0 ? (event.sign * side[j] < 0) : (event.reflected[bin[j]] != 0.))))) ++bin[j];
    }
  }

  // See `Projection::run()` for the model and derivation.
  bool setup_nested(const double* I, bool scaled) {
    if (event.best || n < 3) return false;
    Vec unit(n, 1.0);
    if (scaled) std::copy(event.se, event.se + n, unit.begin());
    auto entry = [&](int i, int j) { return I[i * n + j] / (unit[i] * unit[j]); };
    double common = infinity;
    for (int i = 1; i < n; ++i)
      for (int j = 0; j < i; ++j)
        common = std::min(common, entry(i, j));
    if (common < 0.0 || !std::isfinite(common)) return false;
    auto close = [](double a, double b) {
      return std::abs(a - b) <= 64.0 * std::numeric_limits<double>::epsilon() *
                                    std::max(std::abs(a), std::abs(b));
    };
    std::vector<std::vector<int>> groups;
    std::vector<int> owner(n, -1);
    Vec extra;
    for (int i = 0; i < n; ++i) if (owner[i] < 0) {
      int id = static_cast<int>(groups.size());
      groups.emplace_back(1, i);
      owner[i] = id;
      double level = common;
      for (int j = i + 1; j < n; ++j) if (!close(entry(i, j), common)) {
        if (owner[j] >= 0) return false;
        level = entry(i, j);
        groups.back().push_back(j);
        owner[j] = id;
      }
      if (!(level >= common)) return false;
      extra.push_back(level - common);
    }
    if (groups.size() == 1 || groups.size() == static_cast<std::size_t>(n)) return false;
    Vec rsd(n);
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < i; ++j) {
        double pred = common + (owner[i] == owner[j] ? extra[owner[i]] : 0.0);
        if (!close(pred, entry(i, j))) return false;
      }
      double v = entry(i, i) - common - extra[owner[i]];
      if (!(v > 0.0) || !std::isfinite(v)) return false;
      rsd[i] = unit[i] * std::sqrt(v);
    }
    is_nested = true;
    nested_scaled = scaled;
    nested_parent = std::sqrt(common);
    nested_unit = std::move(unit);
    nested_extra.resize(extra.size());
    for (std::size_t g = 0; g < extra.size(); ++g) nested_extra[g] = std::sqrt(extra[g]);
    nested_res_sd = std::move(rsd);
    nested_owner = std::move(owner);
    nested_groups = std::move(groups);
    nested_cov.assign(I, I + static_cast<std::size_t>(n) * n);
    return true;
  }

  // See `Projection::run()` for the model and derivation.
  bool setup(const double* H, const double* I) {
    if (event.publication) return false;
    Gaussian h(n,H,true);
    for (int j=0; j<n; ++j) if (h.L[j*n+j] > 0) {
      if (roots.size() == 2) return false;
      roots.emplace_back(n);
      for (int i=j; i<n; ++i) roots.back()[i] = h.L[i*n+j];
    }
    // Even an exempt display coordinate can be correlated with an
    // eligible sibling. Resolve the factor on the entire block.
    Event full = event;
    Vec active(n,1.);
    full.region = active.data();
    if (full.factor(I,load,residual)) {
      for (int j=0; j<n; ++j) {
        if (!(residual[j] > 0.)) return false;
        if (load[j] != 0.) factor = true;
      }
      return true;
    }
    if (setup_nested(I, true) || setup_nested(I, false)) return true;
    return false;
  }

  // At a fixed factor node, integrate the best rank among all siblings
  // except the displayed row. A zero-weight bin for that row may still
  // be published if a sibling wins.
  // See `Projection::run()` for the model and derivation.
  void best_weights(const Vec& probabilities, int axis, Vec& values) const {
    int empty = event.levels + 1;
    Vec current(empty+1), next(empty+1);
    current[empty]=1.;
    for (int j=0; j<n; ++j) if (j != axis && event.region[j]) {
      std::fill(next.begin(),next.end(),0.);
      for (int b=0; b<event.bins; ++b) for (int k=1; k<=empty; ++k)
        next[std::min(k,int(event.rank[b]))] += current[k] * probabilities[j*event.bins+b];
      current.swap(next);
    }
    for (int b=0; b<event.bins; ++b) {
      int query = event.region[axis] ? int(event.rank[b]) : empty;
      double sum = 0.;
      for (int k=1; k<=empty; ++k) {
        int winner = std::min(k,query);
        sum += current[k] * (winner==empty ? 1. : event.W[winner]);
      }
      values[b] = sum;
    }
  }

  struct CenterTable {
    static constexpr double kStep = 0.05;
    int n = 0;
    Vec inv_sd, log_se_sd, u_min;
    std::vector<int> k_len, k_off;
    Vec weights;
    Vec direct_raw;

    // See `Projection::run()` for the model and derivation.
    void init(const Projection& proj, const ProjectionRule& rule, int nx, int ny) {
      n = proj.n;
      inv_sd.resize(n);
      log_se_sd.resize(n);
      u_min.resize(n);
      k_len.resize(n);
      k_off.assign(n + 1, 0);
      const double z_max = std::max(std::abs(rule.table[0][0]), std::abs(rule.table[rule.n - 1][0]));
      for (int i = 0; i < n; ++i) {
        const double rsd = proj.is_nested ? proj.nested_res_sd[i] : proj.residual[i];
        inv_sd[i] = 1.0 / rsd;
        log_se_sd[i] = std::log(proj.event.se[i] / rsd);
        double half_span = proj.is_nested
            ? (proj.nested_unit[i] * (proj.nested_parent + proj.nested_extra[proj.nested_owner[i]]))
            : (proj.factor ? std::abs(proj.load[i]) : 0.0);
        if (nx > 1) half_span += std::abs(proj.roots[0][i]);
        if (ny > 1) half_span += std::abs(proj.roots[1][i]);
        const double span = std::min(z_max * half_span * inv_sd[i] + 1.0, 24.0);
        const double u0 = proj.mean[i] * inv_sd[i];
        u_min[i] = u0 - span - 2.0 * kStep;
        k_len[i] = static_cast<int>(std::ceil((2.0 * span) / kStep)) + 6;
        k_off[i + 1] = k_off[i] + k_len[i];
      }
      weights.assign(static_cast<std::size_t>(k_off[n]), 0.0);
      direct_raw.assign(static_cast<std::size_t>(n) * proj.count, 0.0);
    }

    // See `Projection::run()` for the model and derivation.
    inline void deposit_log(int i, double loc_i, double log_scale_w, double w_cap, const Projection& proj) {
      const double u_loc = loc_i * inv_sd[i];
      const double pos = (u_loc - u_min[i]) * (1.0 / kStep);
      const int m = static_cast<int>(std::floor(pos));
      const int K = k_len[i];
      // For rare publication events (large inverse normalizer -> log_scale_w > 9),
      // far Gaussian tails (u > 7) carry the bulk of the normalized density and
      // linear cubic interpolation loses relative accuracy; deposit directly in
      // log-space so shift - 0.5*u^2 neither overflows nor drops steep tails.
      if (log_scale_w <= 9.0 && m >= 1 && m + 2 < K) {
        const double scale_w = std::exp(log_scale_w);
        const double t = pos - static_cast<double>(m);
        const double tm1 = t - 1.0, tm2 = t - 2.0, tp1 = t + 1.0;
        double* W = weights.data() + k_off[i] + m;
        W[-1] += scale_w * (-t * tm1 * tm2 * (1.0 / 6.0));
        W[ 0] += scale_w * (tp1 * tm1 * tm2 * 0.5);
        W[ 1] += scale_w * (-tp1 * t * tm2 * 0.5);
        W[ 2] += scale_w * (tp1 * t * tm1 * (1.0 / 6.0));
      } else {
        const double se_inv_sd = proj.event.se[i] * inv_sd[i];
        const double log_w_cap = (w_cap > 0.0) ? std::log(w_cap) : -infinity;
        double* dst = direct_raw.data() + static_cast<std::size_t>(i) * proj.count;
        for (int j = 0; j < proj.count; ++j) {
          const double u = se_inv_sd * proj.grid[j] - u_loc;
          const double lv = log_scale_w - 0.5 * u * u;
          if (lv + log_w_cap > -36.0) dst[j] += std::exp(lv);
        }
      }
    }

    // See `Projection::run()` for the model and derivation.
    void convolve_into(const Projection& proj, Vec& result) const {
      const int cnt = proj.count;
      bool sorted = true;
      for (int j = 1; j < cnt; ++j) {
        if (proj.grid[j] < proj.grid[j - 1]) { sorted = false; break; }
      }
      const double max_w = *std::max_element(proj.event.weights, proj.event.weights + proj.event.bins);
      for (int i = 0; i < n; ++i) {
        const double se_inv_sd = proj.event.se[i] * inv_sd[i];
        const double inv_se_inv_sd = 1.0 / se_inv_sd;
        const double w_cap = proj.event.region[i] ? max_w : 1.0;
        const double u0 = u_min[i];
        const int K = k_len[i];
        const double* W = weights.data() + k_off[i];
        const double* direct_i = direct_raw.data() + static_cast<std::size_t>(i) * cnt;
        Vec acc(direct_i, direct_i + cnt);
        if (w_cap > 0.0) {
          int j_lo = 0, j_hi = 0;
          for (int m = 0; m < K; ++m) {
            const double wm = W[m];
            const double eff = std::abs(wm) * w_cap;
            if (eff <= 1e-15) continue;
            const double u2_max = 2.0 * (std::log(eff) + 34.538776394910684); // eff * exp(-0.5*u^2) > 1e-15
            if (u2_max <= 0.0) continue;
            const double u_max = std::sqrt(u2_max);
            const double um = u0 + static_cast<double>(m) * kStep;
            if (sorted) {
              const double g_lo = (um - u_max) * inv_se_inv_sd;
              const double g_hi = (um + u_max) * inv_se_inv_sd;
              // Rewind j_lo if u_max grew relative to previous bin.
              while (j_lo > 0 && proj.grid[j_lo - 1] >= g_lo) --j_lo;
              while (j_lo < cnt && proj.grid[j_lo] < g_lo) ++j_lo;
              if (j_hi < j_lo) j_hi = j_lo;
              while (j_hi < cnt && proj.grid[j_hi] <= g_hi) ++j_hi;
              for (int j = j_lo; j < j_hi; ++j) {
                const double u = se_inv_sd * proj.grid[j] - um;
                acc[j] += wm * std::exp(-0.5 * u * u);
              }
            } else {
              for (int j = 0; j < cnt; ++j) {
                const double u = se_inv_sd * proj.grid[j] - um;
                const double u2 = u * u;
                if (u2 <= u2_max) acc[j] += wm * std::exp(-0.5 * u2);
              }
            }
          }
        }
        double* dst = result.data() + static_cast<std::size_t>(i) * cnt;
        if (proj.event.region[i]) {
          for (int j = 0; j < cnt; ++j) {
            const double wj = proj.event.weights[proj.bin[j]];
            const double v = acc[j] > 0.0 ? acc[j] : 0.0;
            if (wj > 0.0) dst[j] += wj * v;
          }
        } else {
          for (int j = 0; j < cnt; ++j) dst[j] += (acc[j] > 0.0 ? acc[j] : 0.0);
        }
      }
    }
  };

  // Keep the conditional normal density and the publication probability
  // on the same latent node. Ratio formation uses log weights, including
  // the factor quadrature mass and the retained-context mass.
  // See `Projection::run()` for the model and derivation.
  bool accumulate(const Vec& center, double log_mass, const ProjectionRule& rule,
                  CenterTable* tbl, Vec& result, double& discrepancy) const {
    int k = event.bins;
    Vec location(n), portions(n), prob(k), siblings(k), multiplier(k);
    Vec probabilities(event.best ? n*k : 0);
    const double normalizer = event.factor_integral(center.data(),load,residual);
    if (!std::isfinite(normalizer)) return false;
    ActiveCuts ac;
    if (!event.best) ac.build(event.cuts, event.weights, k);
    const double max_w = *std::max_element(event.weights, event.weights + k);
    double integrated = 0.;
    const int steps = factor ? rule.n : 1;
    for (int q=0; q<steps; ++q) {
      double z = factor ? rule.table[q][0] : 0.;
      double w = factor ? std::log(rule.table[q][1]) : 0.;
      double product = 0.;
      int zeros = 0;
      for (int i=0; i<n; ++i) {
        location[i] = center[i] + event.sign*load[i]*z;
        if (!event.region[i]) continue;
        if (event.best) {
          event.probabilities(i,event.sign*location[i],residual[i],prob);
          std::copy(prob.begin(),prob.end(),probabilities.begin()+i*k);
        } else {
          const double p_row = eval_active_row(event.sign*location[i], event.se[i], residual[i], ac);
          const double lp = (p_row > 1e-300) ? std::log(p_row)
                                             : log_eval_active_row(event.sign*location[i], event.se[i], residual[i], ac);
          if (!std::isfinite(lp)) ++zeros;
          else product += lp;
          portions[i] = lp;
        }
      }
      double node = event.best ? event.conditional(center.data(),load,residual,z) :
        (zeros ? -infinity : product);
      integrated += std::exp(w+node-normalizer);
      if (!event.best && tbl) {
        static constexpr double kLogInvSqrt2Pi = -0.91893853320467274178032973640562;
        for (int i=0; i<n; ++i) {
          if (zeros > int(!std::isfinite(portions[i]))) continue;
          const double log_scale_w = w + log_mass - normalizer + tbl->log_se_sd[i] +
                                     product - (zeros ? 0.0 : portions[i]) + kLogInvSqrt2Pi;
          if (!std::isfinite(log_scale_w)) return false;
          const double w_cap = event.region[i] ? max_w : 1.0;
          if (w_cap <= 0.0 || log_scale_w + std::log(w_cap) <= -26.0) continue;
          tbl->deposit_log(i, location[i], log_scale_w, w_cap, *this);
        }
      } else {
        for (int i=0; i<n; ++i) {
          if (event.best) best_weights(probabilities,i,siblings);
          else if (zeros > int(!std::isfinite(portions[i]))) continue;
          double shift = w+log_mass-normalizer + std::log(event.se[i]/residual[i]);
          if (!event.best) shift += product - (zeros ? 0. : portions[i]);
          for (int b=0; b<k; ++b) {
            double value = event.best ? siblings[b] : (event.region[i] ? event.weights[b] : 1.);
            if (value==0.) multiplier[b]=0.;
            else {
              multiplier[b]=std::exp(shift+std::log(value));
              if (!std::isfinite(multiplier[b])) return false;
            }
          }
          for (int j=0; j<count; ++j) {
            double wj = multiplier[bin[j]];
            if (wj>0.) result[i*count+j] += wj * phi((event.se[i]*grid[j]-location[i])/residual[i]);
          }
        }
      }
    }
    discrepancy += std::exp(log_mass)*std::abs(integrated-1.);
    return std::isfinite(discrepancy);
  }

  // See `Projection::run()` for the model and derivation.
  bool accumulate_nested(const Vec& center, double log_mass, const ProjectionRule& rule,
                         double tolerance, CenterTable& tbl, double& discrepancy) const {
    const int k = event.bins;
    const std::size_t G = nested_groups.size();
    // event.nested() already tightens by *0.2 internally (reltol*0.2), so
    // matching kRelTol to tolerance keeps normalizer error well below tolerance.
    double tight_opt[7];
    std::copy_n(event.opt, 7, tight_opt);
    tight_opt[opt_idx(SelectionOpt::kRelTol)] =
        std::min(event.opt_val(SelectionOpt::kRelTol), tolerance);
    Event tight_event = event;
    tight_event.opt = tight_opt;
    const double normalizer = tight_event.nested(center.data(), nested_cov.data(), nested_scaled);
    if (!std::isfinite(normalizer)) return false;

    ActiveCuts ac;
    ac.build(event.cuts, event.weights, k);
    Vec log_pg(G);
    const int steps0 = (nested_parent > 0.0) ? rule.n : 1;
    double integrated = 0.0;
    const double max_w = *std::max_element(event.weights, event.weights + k);

    // Precompute per-group node counts and offsets so Pass 1 caches row
    // locations and log probabilities for Pass 2 without recomputing erfc.
    std::vector<int> g_steps(G), g_qoff(G + 1, 0), g_roff(G + 1, 0);
    for (std::size_t g = 0; g < G; ++g) {
      g_steps[g] = (nested_extra[g] > 0.0) ? rule.n : 1;
      g_qoff[g + 1] = g_qoff[g] + g_steps[g];
      g_roff[g + 1] = g_roff[g] + g_steps[g] * static_cast<int>(nested_groups[g].size());
    }
    std::vector<double> g_prod(static_cast<std::size_t>(g_qoff[G]));
    std::vector<int> g_zeros(static_cast<std::size_t>(g_qoff[G]));
    std::vector<double> g_row_loc(static_cast<std::size_t>(g_roff[G]));
    std::vector<double> g_row_logp(static_cast<std::size_t>(g_roff[G]));

    for (int q0 = 0; q0 < steps0; ++q0) {
      const double z0 = (nested_parent > 0.0) ? rule.table[q0][0] : 0.0;
      const double w0 = (nested_parent > 0.0) ? std::log(rule.table[q0][1]) : 0.0;
      double log_p_all = 0.0;
      int zero_grps = 0;

      // Pass 1: exact group log normalizers given z0, caching inner states.
      for (std::size_t g = 0; g < G; ++g) {
        const auto& rows_g = nested_groups[g];
        const int ng = static_cast<int>(rows_g.size());
        const double eg = nested_extra[g];
        const int steps1 = g_steps[g];
        const int q_base = g_qoff[g];
        const int r_base = g_roff[g];
        double acc_g = -infinity;
        for (int q1 = 0; q1 < steps1; ++q1) {
          const double z1 = (eg > 0.0) ? rule.table[q1][0] : 0.0;
          const double w1 = (eg > 0.0) ? std::log(rule.table[q1][1]) : 0.0;
          const int r_off = r_base + q1 * ng;
          double prod = 0.0;
          int zeros = 0;
          for (int idx = 0; idx < ng; ++idx) {
            const int i = rows_g[idx];
            const double loc_i = center[i] + event.sign * nested_unit[i] * (nested_parent * z0 + eg * z1);
            g_row_loc[r_off + idx] = loc_i;
            if (!event.region[i]) {
              g_row_logp[r_off + idx] = 0.0;
              continue;
            }
            const double p_row = eval_active_row(event.sign * loc_i, event.se[i], nested_res_sd[i], ac);
            const double lp = (p_row > 1e-300) ? std::log(p_row)
                                               : log_eval_active_row(event.sign * loc_i, event.se[i], nested_res_sd[i], ac);
            g_row_logp[r_off + idx] = lp;
            if (!std::isfinite(lp)) ++zeros;
            else prod += lp;
          }
          g_prod[q_base + q1] = prod;
          g_zeros[q_base + q1] = zeros;
          if (!zeros) acc_g = Event::logadd(acc_g, w1 + prod);
        }
        log_pg[g] = acc_g;
        if (acc_g == -infinity) ++zero_grps;
        else log_p_all += acc_g;
      }
      if (!zero_grps) integrated += std::exp(w0 + log_p_all - normalizer);

      // Pass 2: deposit projected Gaussian weights onto the 1D center table.
      for (std::size_t g = 0; g < G; ++g) {
        if (zero_grps > int(log_pg[g] == -infinity)) continue;
        const double log_p_others = log_p_all - (log_pg[g] == -infinity ? 0.0 : log_pg[g]);
        const auto& rows_g = nested_groups[g];
        const int ng = static_cast<int>(rows_g.size());
        const double eg = nested_extra[g];
        const int steps1 = g_steps[g];
        const int q_base = g_qoff[g];
        const int r_base = g_roff[g];

        for (int q1 = 0; q1 < steps1; ++q1) {
          const double w1 = (eg > 0.0) ? std::log(rule.table[q1][1]) : 0.0;
          const double prod = g_prod[q_base + q1];
          const int zeros = g_zeros[q_base + q1];
          const int r_off = r_base + q1 * ng;
          for (int idx = 0; idx < ng; ++idx) {
            const int i = rows_g[idx];
            const double lp_i = g_row_logp[r_off + idx];
            if (zeros > int(!std::isfinite(lp_i))) continue;
            static constexpr double kLogInvSqrt2Pi = -0.91893853320467274178032973640562;
            const double log_scale_w = w0 + w1 + log_mass + log_p_others - normalizer +
                                       tbl.log_se_sd[i] + prod - (zeros ? 0.0 : lp_i) + kLogInvSqrt2Pi;
            if (!std::isfinite(log_scale_w)) return false;
            const double w_cap = event.region[i] ? max_w : 1.0;
            if (w_cap <= 0.0 || log_scale_w + std::log(w_cap) <= -26.0) continue;
            tbl.deposit_log(i, g_row_loc[r_off + idx], log_scale_w, w_cap, *this);
          }
        }
      }
    }
    discrepancy += std::exp(log_mass) * std::abs(integrated - 1.0);
    return std::isfinite(discrepancy);
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
  // BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
  // same quantities.
  //' Gaussian factor projection of a publication event
  //'
  //' Computes the sum of row densities for `.project_part()` and the batched projection.
  //'
  //' @section Model and estimand of factor projection:
  //' As in `.project_event()`, let the Gaussian context be
  //' \eqn{C\sim N(m,H)}. At fixed context the candidate has law \eqn{N(C,I)}
  //' tilted by the reporting weight \eqn{W} divided by \eqn{A(C)=E[W|C]}.
  //' The target is the sum of the marginal densities of
  //' \eqn{Y_i/\mathrm{se}_i} after averaging over contexts. Here the
  //' integrated covariance \eqn{I} admits a Gaussian factor representation
  //' with independent residuals given the factors.
  //'
  //' @section Derivation:
  //' 1. `setup()` factors \eqn{H=RR^\top} with up to two active columns.
  //'    A context node gives `center` \eqn{c=m+Rx}. At a common standard
  //'    normal node \eqn{t}, `accumulate()` uses location
  //'    \eqn{l_i=c_i+s\,\mathrm{load}_i t} and residual SD \eqn{d_i}.
  //'    The direction \eqn{s=\pm1} merely reflects the factor. For query
  //'    bin \eqn{b} define \eqn{B_i(b)=E[W|c,t,Y_i\text{ in bin }b]}.
  //'    Independence of the residuals makes this constant inside the bin.
  //' 2. With context and factor probability weights \eqn{p_x,p_t}, the
  //'    contribution to row \eqn{i} at grid point \eqn{z} is
  //'    \deqn{\frac{p_xp_t}{A(c)}\frac{\mathrm{se}_i}{d_i}\phi\left(\frac{\mathrm{se}_i z-l_i}{d_i}\right)B_i(b).}
  //'    The SE is the Jacobian. `normalizer` is the log mass integrated over
  //'    factors at this context. For product selection let \eqn{P_j} be the
  //'    row's conditional mean weight (`portions` stores logs). Then
  //'    \eqn{B_i(b)=w_i(b)\prod_{j\ne i}P_j}, taking exempt weights as one.
  //' 3. For best selection `best_weights()` starts with unit mass on an empty
  //'    rank worse than all others. For each eligible sibling with bin
  //'    probabilities \eqn{p_{jb}}, update the mass of the best rank by
  //'    \deqn{q'_{h}=\sum_{k,b:\min(k,r_b)=h}q_k p_{jb}.}
  //'    Average the weight at the minimum of the final rank and the query
  //'    rank. An exempt query has empty rank and an empty event weighs one.
  //' 4. For nested products `setup_nested()` checks that off-diagonals divided
  //'    by the two row units are a common variance plus a group excess for
  //'    siblings. The remaining diagonal gives the residual variance. Replace
  //'    the factor shift by \eqn{s u_i(a t_0+b_g t_g)}. At each parent node
  //'    `accumulate_nested()` first forms `log_pg` for
  //'    \deqn{P_g(t_0)=\sum_{t_g}p_{t_g}\prod_{j\in g}P_j(t_0,t_g).}
  //'    For row \eqn{i\in g}, multiply other groups' masses by the within-group
  //'    sibling product and sum step 2 over its own group and parent nodes.
  //' 5. For tabulated products `deposit_log()` includes \eqn{1/\sqrt{2\pi}}
  //'    in `log_scale_w` and defers the query weight. Approximate a kernel
  //'    centered a fraction \eqn{f} along a grid interval of width 0.05 in
  //'    residual SDs by cubic interpolation. At offsets
  //'    \eqn{k\in\{-1,0,1,2\}} deposit the coefficient
  //'    \eqn{\prod_{j\ne k}(f-j)/(k-j)} times its scale. Large scales or
  //'    centers outside the stencil use direct evaluation. `convolve_into()`
  //'    sums Gaussian exponentials, discards negative interpolation artifacts
  //'    and applies the query weight.
  //' 6. Refine Hermite rules, checking integrated weight against \eqn{A(c)},
  //'    resolution relative to residual SD and changes relative to each row's
  //'    peak. Product projection skips context nodes whose probability mass
  //'    is below \eqn{10^{-6}} times the working tolerance. The table method
  //'    also omits small deposits and Gaussian tail terms. Sum the resolved
  //'    rows. Otherwise request general conditioning.
  //'
  //' @section What must not change:
  //' Normalize at each retained context. Keep the queried row in the denominator
  //' and all eligible competitors in the numerator. Refinement bounds neither
  //' interpolation error nor the total omitted contribution.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-phase-ab-regressions.R`, `tests/testthat/test-zplot.R` and `tests/testthat/test-maths-m3.R`.
  //'
  //' @param out Destination for the summed density on the supplied grid.
  //' @return True on success, false to request the general projection.
  //' @noRd
  bool run(double* out) const {
    const double rel_opt = event.opt_val(rm::sel::SelectionOpt::kRelTol);
    const double tolerance = is_nested ? rel_opt : std::min(rel_opt, 1.e-5);
    const bool use_table = !event.best && (is_nested || (factor && !roots.empty()));
    Vec last;
    double budget = event.opt_val(rm::sel::SelectionOpt::kMaxPoints) * event.opt_val(rm::sel::SelectionOpt::kScrambles);
    double width = infinity;
    if (is_nested) {
      for (int i = 0; i < n; ++i) {
        const double u = nested_unit[i];
        const double eg = nested_extra[nested_owner[i]];
        double variance = u * u * (nested_parent * nested_parent + eg * eg);
        for (const Vec& root : roots) variance += root[i] * root[i];
        if (variance > 0.0) width = std::min(width, nested_res_sd[i] / std::sqrt(variance));
      }
    } else {
      for (int i=0; i<n; ++i) {
        double variance = load[i]*load[i];
        for (const Vec& root: roots) variance += root[i]*root[i];
        if (variance>0.) width=std::min(width,residual[i]/std::sqrt(variance));
      }
    }
    Vec center(n);
    CenterTable tbl;
    for (auto rule: {ProjectionRule{9,gh9},ProjectionRule{15,gh15},ProjectionRule{25,gh25},
                     ProjectionRule{41,gh41},ProjectionRule{67,gh67},ProjectionRule{105,gh105}}) {
      const int nx = roots.empty() ? 1 : rule.n;
      const int ny = roots.size()<2 ? 1 : rule.n;
      if (roots.size()==2 && (budget -= nx*ny) < 0.) return false;
      Vec current(n*count);
      double discrepancy = 0.;
      if (use_table) tbl.init(*this, rule, nx, ny);
      for (int ix=0; ix<nx; ++ix) for (int iy=0; iy<ny; ++iy) {
        double mass = 0.;
        if (nx>1) mass += std::log(rule.table[ix][1]);
        if (ny>1) mass += std::log(rule.table[iy][1]);
        if (!event.best && (nx > 1 || ny > 1) && std::exp(mass) < 1e-6 * tolerance) continue;
        for (int i=0; i<n; ++i) {
          center[i]=mean[i];
          if (nx>1) center[i]+=roots[0][i]*rule.table[ix][0];
          if (ny>1) center[i]+=roots[1][i]*rule.table[iy][0];
        }
        const bool ok = is_nested
            ? accumulate_nested(center, mass, rule, tolerance, tbl, discrepancy)
            : accumulate(center, mass, rule, use_table ? &tbl : nullptr, current, discrepancy);
        if (!ok) return false;
      }
      if (use_table) tbl.convolve_into(*this, current);
      // The exact factor integral bounds normalization error separately
      // from pointwise changes in the displayed curve. Require resolution
      // of the narrowest Gaussian and compare peaks for each axis.
      bool resolved = discrepancy <= tolerance && (!factor && !is_nested && roots.empty());
      if (!last.empty() && discrepancy <= tolerance && width >= .8*pi/std::sqrt(rule.n+.5)) {
        resolved=true;
        for (int i=0; i<n; ++i) {
          double peak=0., error=0.;
          for (int j=0; j<count; ++j) {
            double value=current[i*count+j];
            peak=std::max(peak,value);
            error=std::max(error,std::abs(value-last[i*count+j]));
          }
          if (error>tolerance*peak) resolved=false;
        }
      }
      if (resolved) {
        for (int j=0; j<count; ++j) {
          out[j]=0.;
          for (int i=0; i<n; ++i) out[j]+=current[i*count+j];
          if (!std::isfinite(out[j])) return false;
        }
        return true;
      }
      last.swap(current);
    }
    return false;
  }
};
} // namespace rm::sel

#endif // ROBMA_PROJECTION_H
