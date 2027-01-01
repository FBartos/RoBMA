#ifndef ROBMA_SELECTION_EXCHANGE_H
#define ROBMA_SELECTION_EXCHANGE_H

#include "selection_event.h"

namespace rm::sel {

// See ExchangeLaw::propose() for the residual law and weight scaling.
struct ExchangeLaw {
  const Event& event;
  const double* mean;
  Vec L;
  ActiveCuts active;
  Vec weight, log_weight;

  ExchangeLaw(const Event& e, const double* mu) : event(e), mean(mu) {
    active.build(e.cuts, e.weights, e.bins);
    const double top = *std::max_element(active.w, active.w + active.n_cuts + 1);
    for (int k = 0; k <= active.n_cuts; ++k) {
      weight.push_back(active.w[k] / top);
      log_weight.push_back(std::log(active.w[k]));
    }
  }

  // See ExchangeLaw::score() for the signed bin convention.
  int interval(int row, const Vec& z) const {
    double y = mean[row];
    for (int k = 0; k <= row; ++k) y += L[row * event.n + k] * z[k];
    y *= event.sign;
    int bin = 0;
    while (bin < active.n_cuts && y < active.cuts[bin] * event.se[row]) ++bin;
    return bin;
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Publication score at a shared residual
  //'
  //' Evaluates the log weight for either endpoint in `exchange_correction()`.
  //'
  //' @section Model and estimand of the auxiliary score:
  //' At a fixed endpoint take \eqn{Y=m+Lz}, with `L` the lower Cholesky
  //' factor of the full covariance. The product weight is \eqn{H(z)}.
  //'
  //' @section Derivation:
  //' 1. In `interval` multiply the outcome by `event.sign` and count descending
  //'    thresholds strictly above it. Use the sampling SE in each threshold.
  //' 2. Sum the original `log_weight` for the resulting bins over eligible
  //'    rows only. A row outside `region` still enters later rows through `L`.
  //'
  //' @section What must not change:
  //' Compare both endpoints at the same residual. The rescaled rejection
  //' weights have different constants at different endpoints.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-selection-exchange.R`
  //' * `tests/testthat/test-corrected-sampler.R`
  //' * `maths/checks/selection-exchange.py`
  //' @noRd
  double score(const Vec& z) const {
    double result = 0.;
    for (int i = 0; i < event.n; ++i)
      if (event.region[i]) result += log_weight[interval(i, z)];
    return result;
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Direct draw from a selected Gaussian block
  //'
  //' One rejection attempt for `exchange_correction()`.
  //'
  //' @section Model and estimand of the selected residual:
  //' Given original mean \eqn{m} and covariance \eqn{C=LL^\top}, the required
  //' density in residual coordinates is \eqn{p(z)=\phi_I(z)H(z)/Z}, where
  //' \eqn{H} is the product in `ExchangeLaw::score()` and \eqn{Z=E_{\phi_I}H}.
  //'
  //' @section Derivation:
  //' 1. In \eqn{y=m+Lz}, the Jacobian \eqn{|\det L|} cancels the normal
  //'    determinant. Draw independent standard normals in row order.
  //' 2. With `top` equal to the largest weight and \eqn{d} eligible rows,
  //'    compare a single uniform `u` to \eqn{H(z)/\mathrm{top}^d}. Each
  //'    factor of `p` is at most one, so a failed prefix cannot recover.
  //' 3. The acceptance probability is \eqn{Z/\mathrm{top}^d}. Dividing the
  //'    accepted joint density by this probability gives the required law.
  //'    Return the sum of unscaled log weights in `score`.
  //'
  //' @section What must not change:
  //' Use the chain RNG and the full covariance even if the proposal used
  //' rounded moments. The uniform is shared by the entire product.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-selection-exchange.R`
  //' * `tests/testthat/test-corrected-sampler.R`
  //' * `maths/checks/selection-exchange.py`
  //' @noRd
  bool propose(const bt_exchange_request_v1& r, Vec& z, double& score) const {
    const double u = r.uniform(r.rng);
    double p = 1.;
    score = 0.;
    for (int i = 0; i < event.n; ++i) {
      z[i] = r.normal(r.rng);
      if (event.region[i]) {
        const int bin = interval(i, z);
        p *= weight[bin];
        if (p < u) return false;
        score += log_weight[bin];
      }
    }
    return true;
  }
};

// See ExchangeEnvelope::build() for the mixture over constraints.
struct ExchangeEnvelope {
  static constexpr int max_rows = kExchangeMaxRows;
  struct Cell {
    double direction[max_rows] = {};
    double threshold = 0.;
    int mark[max_rows] = {};  // zero: unrestricted; +/-k: above/below cut k
  };
  std::vector<Cell> cells;
  Vec cumulative;

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Half-space envelope for rare publication events
  //'
  //' Constructs a mixture for `ExchangeEnvelope::propose()`.
  //'
  //' @section Model and estimand of the rejection envelope:
  //' For the selected residual of `ExchangeLaw::propose()` let \eqn{w} be
  //' each row's weight divided by its maximum. The envelope must dominate
  //' \eqn{\phi_I(z)\prod_i w_i(z)} pointwise.
  //'
  //' @section Derivation:
  //' 1. Accept a monotone sequence or one falling then rising in bin order.
  //'    Start at `minimum`. Each positive adjacent difference `step` adds
  //'    its magnitude above the cut and each negative difference adds its
  //'    magnitude below it. On either side of the minimum these increments
  //'    telescope to the bin value.
  //' 2. Expand the product. A `Cell` has coefficient \eqn{a} (`mass` before
  //'    truncation) equal to the product of the chosen terms and constraints
  //'    \eqn{A_i z\ge b_i}. Here \eqn{A_i} is the signed row of `L` and
  //'    \eqn{b_i} is `cut`, the signed distance from the mean. `mark` stores
  //'    the side and index. The minimum adds no constraint.
  //' 3. Sum constraints violated at zero with factors
  //'    \eqn{b_i/\|A_i\|^2} (`scale`). Normalize both sides by the norm of
  //'    the resulting vector. Every feasible point satisfies the weaker
  //'    \eqn{d^\top z\ge h} for `direction` \eqn{d} and `threshold` \eqn{h}.
  //'    Without such constraints use the entire space.
  //' 4. The integral of each envelope term is \eqn{a\Phi(-h)} for a unit
  //'    direction, or \eqn{a} without truncation. Store prefix sums in
  //'    `cumulative`. Decline an unsupported shape, excessive cell count,
  //'    invalid direction or insufficient total mass before drawing.
  //'
  //' @section What must not change:
  //' A containing half-space is only a proposal. Check the original
  //' intersection, including constraints satisfied at zero.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-selection-exchange.R`
  //' * `tests/testthat/test-corrected-sampler.R`
  //' * `maths/checks/selection-exchange.py`
  //' @noRd
  bool build(const ExchangeLaw& law, int max_draws) {
    const auto& e = law.event;
    if (e.n > max_rows) return false;
    const int bins = law.active.n_cuts + 1;
    bool rising = false;
    for (int j = 1; j < bins; ++j) {
      if (law.weight[j] > law.weight[j - 1]) rising = true;
      else if (rising) return false;
    }
    const double minimum = *std::min_element(law.weight.begin(), law.weight.end());
    int count = 1;
    double variance[max_rows] = {};
    for (int i = 0; i < e.n; ++i) if (e.region[i]) {
      if (count > 20000 / bins) return false;
      count *= bins;
      for (int j = 0; j <= i; ++j) {
        const double l = law.L[i * e.n + j];
        variance[i] += l * l;
      }
    }
    cells.reserve(count);
    cumulative.reserve(count);
    double total = 0.;
    for (int code = 0; code < count; ++code) {
      int v = code;
      Cell cell;
      double mass = 1.;
      for (int i = 0; i < e.n; ++i) if (e.region[i]) {
        const int k = v % bins;
        v /= bins;
        if (k + 1 == bins) { mass *= minimum; continue; }
        const double step = law.weight[k] - law.weight[k + 1];
        const int sign = step > 0. ? 1 : -1;
        cell.mark[i] = sign * (k + 1);
        mass *= std::abs(step);
        // Add the constraints violated at zero with positive coefficients.
        const double cut = sign * (law.active.cuts[k] * e.se[i] - e.sign * law.mean[i]);
        if (cut <= 0.) continue;
        const double scale = cut / variance[i];
        cell.threshold += scale * cut;
        for (int j = 0; j <= i; ++j)
          cell.direction[j] += scale * sign * e.sign * law.L[i * e.n + j];
      }
      if (cell.threshold > 0.) {
        double norm = 0.;
        for (int j = 0; j < e.n; ++j) norm += cell.direction[j] * cell.direction[j];
        norm = std::sqrt(norm);
        if (!(norm > 0.) || !std::isfinite(norm)) return false;
        cell.threshold /= norm;
        for (int j = 0; j < e.n; ++j) cell.direction[j] /= norm;
        mass *= cdf(-cell.threshold);
      }
      if (mass > 0.) {
        total += mass;
        cells.push_back(cell);
        cumulative.push_back(total);
      }
    }
    // All factors lie in [0,1]. Even if subnormals flush to zero, at
    // most one minimum normal per cell can be lost to underflow. Bound
    // its normalized share over the entire attempt budget by one epsilon.
    const double loss = count * std::numeric_limits<double>::min();
    return total > loss * max_draws / std::numeric_limits<double>::epsilon();
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Draw from the envelope and test all cuts
  //'
  //' Implements one attempt under `ExchangeEnvelope::build()`.
  //'
  //' @section Model and estimand of the accepted cell mixture:
  //' A cell with coefficient \eqn{a} has feasible set \eqn{F} inside envelope
  //' \eqn{D}. Sample with joint density proportional to
  //' \eqn{a\phi_I(z)1(z\in D)} and accept exactly on \eqn{F}.
  //'
  //' @section Derivation:
  //' 1. Choose the cell by its integrated envelope mass. Conditional on it,
  //'    a standard Gaussian draw restricted to \eqn{D} divides by that
  //'    region's probability, cancelling the same factor in the cell mass.
  //' 2. For `h` positive, retain the independent orthogonal complement of
  //'    `dot`. Draw `x` above \eqn{h} by a shifted exponential of rate
  //'    \eqn{r=(h+\sqrt{h^2+4})/2} and accept with
  //'    \eqn{\exp[-(x-r)^2/2]}. The resulting kernel is
  //' \deqn{r\exp[-r(x-h)-(x-r)^2/2]\propto\exp(-x^2/2).}
  //' 3. Replace `dot` by `x` along the unit direction. Reject if any `mark`
  //'    fails. Summing \eqn{a1(z\in F)} over cells recovers the scaled
  //'    product weight, hence the same accepted residual as direct rejection.
  //'
  //' @section What must not change:
  //' Return the original `ExchangeLaw::score()`. Overlapping feasible cells
  //' add their coefficients, so a draw must retain its sampled cell.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-selection-exchange.R`
  //' * `tests/testthat/test-corrected-sampler.R`
  //' * `maths/checks/selection-exchange.py`
  //' @noRd
  bool propose(const ExchangeLaw& law, const bt_exchange_request_v1& r, Vec& z, double& score) const {
    const double u = r.uniform(r.rng) * cumulative.back();
    const auto index = std::lower_bound(cumulative.begin(), cumulative.end(), u) - cumulative.begin();
    const auto& cell = cells[index];
    const int n = law.event.n;
    double dot = 0.;
    for (int j = 0; j < n; ++j) {
      z[j] = r.normal(r.rng);
      dot += z[j] * cell.direction[j];
    }
    // Replace the projection on the normal by a truncated standard normal.
    const double h = cell.threshold;
    if (h > 0.) {
      const double rate = (h + std::sqrt(h * h + 4.)) / 2.;
      double x;
      do {
        x = h - std::log(r.uniform(r.rng)) / rate;
      } while (std::log(r.uniform(r.rng)) > -.5 * (x - rate) * (x - rate));
      for (int j = 0; j < n; ++j) z[j] += (x - dot) * cell.direction[j];
    }
    for (int j = 0; j < n; ++j) if (cell.mark[j]) {
      const int bin = law.interval(j, z);
      if (cell.mark[j] > 0 ? bin >= cell.mark[j] : bin < -cell.mark[j]) return false;
    }
    score = law.score(z);
    return true;
  }
};

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Exchange correction for a reversible proposal
//'
//' Returns the log correction used by `rm_eval_selection_proposal()`.
//'
//' @section Model and estimand of the extended selection target:
//' At endpoints \eqn{s=0,1} let \eqn{B_s} (`base` on the log scale) be the
//' Gaussian density at `y` times its observed publication weight. Write
//' \eqn{H_s(z)} for the product at the auxiliary outcome \eqn{m_s+L_s z},
//' \eqn{Z_s=\int\phi_I H_s} and \eqn{p_s=\phi_I H_s/Z_s}.
//' The fitted block contributes \eqn{B_s/Z_s}. The reversible sweep uses
//' a positive surrogate score \eqn{T_s} (`proposal` on the log scale).
//' Its reverse-to-forward probability contributes \eqn{T_0/T_1} for
//' this block. The ordinary correction is
//' \eqn{C Z_0/Z_1}, where \eqn{C=B_1T_0/(B_0T_1)}.
//'
//' @section Derivation:
//' 1. Pair the forward direction with the opposite coin in the reverse
//'    move. For `sets` \eqn{N=16}, write \eqn{r_i=H_0(z_i)/H_1(z_i)}.
//'    At fixed chain state \eqn{x} attach a proposal \eqn{y'} with kernel
//'    \eqn{q(x,dy')}, auxiliary draws and a distinguished index \eqn{i}.
//'    The two extended target measures, omitting the common fair coin, are
//' \deqn{\pi(dx)q(x,dy')\prod_j p_1(z_j)\frac{r_i}{\sum_j r_j},\qquad \pi(dy')q(y',dx)\frac{p_0(z_i)}{N}\prod_{j\ne i}p_1(z_j).}
//'    Both marginalize to the corresponding posterior proposal flow.
//' 2. Their ratio contains \eqn{p_0(z_i)/p_1(z_i)=r_i Z_1/Z_0}.
//'    This cancels both the unknown normalizers and the distinguished
//'    weight. The contribution is \eqn{C\sum_j r_j/N}, independent
//'    of the index. Draw all sets at the proposal and omit the index.
//' 3. With `reverse` set, swap endpoints in the second measure. By symmetry
//'    put the distinguished draw first, at the proposal, and draw the
//'    other \eqn{N-1} at the start. Invert the opposite ratio to obtain
//'    \eqn{C/\left(N^{-1}\sum_j r_j^{-1}\right)}. Accumulate with `Event::logadd()`.
//'    Use one coin across children, multiply their ratios and apply a
//'    single Metropolis test. The two accepted flows are their common minimum.
//' 4. Before simulation check both endpoints for positive weights, dense
//'    product structure and integrated sampling. The surrogate estimate of
//'    success (`log_probability`) selects the envelope at or below
//'    \eqn{10^{-4}}. It need not predict the true cost. If the required
//'    envelope is unavailable, `exact` uses the original integrated scores.
//' 5. For per-attempt success \eqn{a_s}, the probability of a draw within
//'    `attempts` \eqn{M} is \eqn{h_s=1-(1-a_s)^M}. Summing the geometric
//'    waiting probabilities gives joint success density \eqn{h_s p_s(z)}.
//'    Thus the cap selects the route independently of accepted values.
//'    Always request one extra, discarded draw at the start. Forward success
//'    then has probability \eqn{h_1^N h_0}, identical to the paired reverse
//'    move. The other pair has probability \eqn{h_0^N h_1}. Each failure
//'    probability also matches, so on failure integrate the entire block.
//'
//' @section What must not change:
//' Use unrounded endpoints and preserve the common coin, reciprocal of
//' the reverse average, and discarded draw. An integration error must
//' propagate. A capped attempt still counts as simulation.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-selection-exchange.R`
//' * `tests/testthat/test-corrected-sampler.R`
//' * `maths/checks/selection-exchange.py`
//' @noRd
inline double exchange_correction(const double* y, const Event& end, const SelectionArgs& to,
                                  const SelectionArgs& from, double proposed, bt_exchange_request_v1& r) {
  const Event start(end.n, end.bins, from);
  const double proposal_change = proposed - r.previous_log_density;
  auto exact = [&]() {
    return end.logpdf(y, to) - start.logpdf(y, from) - proposal_change;
  };
  if (!exchange_block(end.n) || from.conditioned || to.conditioned || start.best || end.best) return exact();
  for (int j = 0; j < end.bins; ++j)
    if (!(start.weights[j] > 0.) || !(end.weights[j] > 0.)) return exact();

  const SelectionArgs* args[] = {&from, &to};
  const double proposal[] = {r.previous_log_density, proposed};
  constexpr int sets = 16;
  constexpr int attempts = 2000000;
  ExchangeLaw law[] = {{start, from.mean}, {end, to.mean}};
  ExchangeEnvelope envelope[2];
  double base[2];
  for (int s = 0; s < 2; ++s) {
    const auto& e = law[s].event;
    const auto& cov = e.cached_cov(args[s]->cov);
    if (cov.is_r1 || cov.nested.valid) return exact();
    // A lookup for the other endpoint may reuse the same cache slot.
    law[s].L = cov.g->L;
    base[s] = cov.g->logpdf(y, args[s]->mean) + e.observed();
    const double top = *std::max_element(e.weights, e.weights + e.bins);
    int selected = 0;
    for (int i = 0; i < e.n; ++i) selected += (e.region[i] > 0.);
    const double log_probability = base[s] - proposal[s] - selected * std::log(top);
    if (log_probability <= std::log(1e-4) &&
        !envelope[s].build(law[s], (sets + 1) * attempts)) return exact();
  }

  // The discarded draw pairs the cap probability with the reverse move.
  Vec z(end.n);
  double sum = -infinity;
  r.simulated = 1;
  for (int k = 0; k <= sets; ++k) {
    const int s = k == sets ? 0 : (!r.reverse || k == 0 ? 1 : 0);
    double here = 0.;
    bool ok = false;
    for (int i = 0; i < attempts && !ok; ++i) {
      ok = envelope[s].cells.empty() ? law[s].propose(r, z, here) :
                                      envelope[s].propose(law[s], r, z, here);
    }
    if (!ok) return exact();
    if (k == sets) break;
    const double there = law[1 - s].score(z);
    const double difference = s ? there - here : here - there;
    sum = Event::logadd(sum, r.reverse ? -difference : difference);
  }
  const double log_ratio = sum - std::log(double(sets));
  return base[1] - base[0] - proposal_change + (r.reverse ? -log_ratio : log_ratio);
}

} // namespace rm::sel
#endif
