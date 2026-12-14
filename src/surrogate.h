#ifndef ROBMA_SURROGATE_H
#define ROBMA_SURROGATE_H

#include <BayesTools_api.h>

namespace rm {

struct Grid {
  double mean, variance, log_weight;
  int max_rules;
};

struct Surrogate {
  Grid grid;
  bool used = false;
};

// Versioned BayesTools C ABI table validated once on package load.
inline const bt_api_v1* bt_api = nullptr;

}  // namespace rm
#endif
