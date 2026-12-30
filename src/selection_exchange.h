#ifndef ROBMA_SELECTION_EXCHANGE_H
#define ROBMA_SELECTION_EXCHANGE_H

#include "selection_event.h"

#ifndef BT_HAS_EXCHANGE_REQUEST_V1
#error "Install BayesTools with exchange corrections before building RoBMA."
#endif

namespace rm::sel {

// Write a selected block as y = mu + L z. The auxiliary density is
// phi(z) W(mu + L z) / Z. Comparing both endpoints at the same z cancels
// the Gaussian densities, including the two determinants.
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

  int interval(int row, const Vec& z) const {
    double y = mean[row];
    for (int k = 0; k <= row; ++k) y += L[row * event.n + k] * z[k];
    y *= event.sign;
    int bin = 0;
    while (bin < active.n_cuts && y < active.cuts[bin] * event.se[row]) ++bin;
    return bin;
  }

  double score(const Vec& z) const {
    double result = 0.;
    for (int i = 0; i < event.n; ++i)
      if (event.region[i]) result += log_weight[interval(i, z)];
    return result;
  }

  // Reject as soon as the partial product falls below the uniform.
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

// For a monotone or two-tailed weight function, the minimum plus positive
// multiples of half-line indicators reproduces each weight. Expand the
// product across rows. Every term is an intersection of linear constraints.
// Propose from a containing half-space, then check all the constraints.
struct ExchangeEnvelope {
  static constexpr int max_rows = kExchangeMaxRows;
  struct Cell {
    double direction[max_rows] = {};
    double threshold = 0.;
    int mark[max_rows] = {};  // zero: unrestricted; +/-k: above/below cut k
  };
  std::vector<Cell> cells;
  Vec cumulative;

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

  // Heads draws N sets at the proposal. Tails draws one there and N-1 at
  // the start, using the reciprocal of the reverse average. The final draw
  // at the start is discarded. Its only purpose is to equalize the chance
  // of exhausting the attempt budget in an update and its reverse.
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
