#ifndef ROBMA_SURROGATE_H
#define ROBMA_SURROGATE_H

namespace rm {

struct Grid {
  double mean, variance, log_weight;
  int max_rules;
};

struct Surrogate {
  Grid grid;
  bool used = false;
};

// Bound once on package load. During JAGS callbacks this is a pure
// native lookup of the current proposal in the sampler's thread.
using Proposal = double* (*)();
inline Proposal active_proposal=nullptr;

} // namespace rm
#endif
