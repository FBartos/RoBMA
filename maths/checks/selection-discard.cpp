// Compile as C++20 with -Isrc and the package include paths.
// Link with src/selection_integrals.o and the JAGS math library.
#include "selection_exchange.h"
#include <iostream>

int main() {
  using namespace rm::sel;
  const double y[5] = {}, se[] = {1, 1, 1, 1, 1}, cut = 0, reflected = 0;
  const double low[5] = {-.5}, high[5] = {.5}, weights[] = {1, .5}, rank[] = {1, 2};
  const double region[5] = {1}, options[] = {1, 0, 512, 8192, 8, .005, 1};
  double cov[25];
  for (int i = 0; i < 5; ++i) for (int j = 0; j < 5; ++j)
    cov[5*i+j] = std::pow(.3, std::abs(i-j));
  SelectionArgs from{low, cov, se, &cut, weights, rank, region, options, &reflected};
  SelectionArgs to = from;
  to.mean = high;
  const Event end(5, 2, to);

  // The first row alone is selected. With zero residuals the starting
  // endpoint accepts with probability 1/2 and the proposal always accepts.
  // Force the discarded start draw to exhaust the full attempt budget.
  for (int reverse : {0, 1}) {
    int attempts = 0;
    bt_exchange_request_v1 request{};
    request.reverse = reverse;
    request.rng = &attempts;
    request.normal = [](void*) { return 0.; };
    request.uniform = [](void* p) {
      auto& count = *static_cast<int*>(p);
      return ++count <= 16 ? .25 : .75;
    };
    const double change = exchange_correction(y, end, to, from, 0., request);
    // Equal observed Gaussian densities and equal surrogate scores leave
    // just the ratio of Z(m) = (1 + Phi(m)) / 2.
    const double expected = std::log((1. + cdf(-.5)) / (1. + cdf(.5)));
    std::cout << reverse << " attempts " << attempts << " change " << change << " expected " << expected << "\n";
    if (attempts != 16 + 2000000 || !(std::abs(change - expected) < 1e-10)) return 1;
  }
}
