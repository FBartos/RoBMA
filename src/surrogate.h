#ifndef ROBMA_SURROGATE_H
#define ROBMA_SURROGATE_H

#include <BayesTools_api.h>

namespace rm {

// See `Event::proposal()` for units and the quadrature rule limit.
struct Grid {
  double mean, variance, log_weight;
  int max_rules;
};

// `Event::proposal_logpdf()` sets used when the denominator is approximate.
// exchange permits moment matching. Only the paired hook draws auxiliaries.
struct Surrogate {
  Grid grid;
  bool used = false;
  bool exchange = false;
};

// Versioned BayesTools C ABI table validated once on package load.
inline const bt_api_v2* bt_api = nullptr;

}  // namespace rm

// See `rm_eval_selection_proposal()` in selection_jags.cpp for the score and correction.
extern "C" bt_status_t rm_eval_selection_proposal(
    void* user_data,
    const double* value,
    int64_t value_len,
    const double* const* parents,
    const int64_t* parent_lens,
    int32_t n_parents,
    bt_proposal_grid_v1* grid,
    double* out_log_density,
    bt_error_v1* err) noexcept;

#endif
