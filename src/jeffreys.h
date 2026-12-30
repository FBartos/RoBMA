// The Jeffreys prior of the heterogeneity SD t in the marginal normal model
//   y ~ N(X b, M),  M = V + T,  T = t^2 S,
// given all other parameters of S. The Fisher information about t is
//   I(t) = tr[(M^-1 dM/dt)^2] / 2 = 2 tr[(M^-1 T)^2] / t^2
// for any mean, and it is orthogonal to b. The density is written as
//   sqrt(I(t)) / sqrt(2 r) = h / t,  h^2 = tr[(M^-1 T)^2] / r,
// with the rank r of S. h goes to one for a large t, whatever the values of
// the other parameters, so that the prior has the same constant for all of them.
#pragma once
#include <cmath>
#include <limits>
#include <vector>

namespace jeffreys {

// tr[(M^-1 T)^2] for independent groups with V = diag(v) and
// T = t^2 (diag((1 - share) a) + share sqrt(a) sqrt(a)' within groups).
// Every term of the sum is nonnegative. 'group' holds 1, ..., G.
inline double clustered(double t, const double* v, const double* a, double share,
                        const double* group, int n, int groups) {
  const double t2 = t * t;
  double total = 0.0;
  if (share == 0.0 || groups == 0) {
    for (int i = 0; i < n; ++i) {
      const double w = t2 * a[i] / (v[i] + t2 * a[i]);
      total += w * w;
    }
    return total;
  }
  // M^-1 T = diag(w) + u z' in a group, with the loadings l = t sqrt(share a),
  // D = v + t^2 (1 - share) a, w = 1 - v / D, u = l / D and z = u v / (1 + l'u)
  std::vector<double> q(groups, 0.0), cross(groups, 0.0), square(groups, 0.0);
  for (int i = 0; i < n; ++i) {
    const int g = static_cast<int>(group[i]) - 1;
    const double within = t2 * (1.0 - share) * a[i], D = v[i] + within;
    const double l2 = t2 * share * a[i], w = within / D, uz = l2 / D * (v[i] / D);
    total += w * w;
    q[g] += l2 / D;
    cross[g] += w * uz;
    square[g] += uz;
  }
  for (int g = 0; g < groups; ++g) {
    const double d = 1.0 + q[g];
    total += 2.0 * cross[g] / d + square[g] / d * (square[g] / d);
  }
  return total;
}

// The same for one block of dense matrices: S in the lower triangle of 'S'
// and V in 'V', both m by m. Returns NaN if M is not positive definite.
inline double dense(double t, const double* V, const double* S, int m, std::vector<double>& work) {
  const double t2 = t * t;
  work.assign(2 * static_cast<std::size_t>(m) * m, 0.0);
  double* L = work.data();
  double* B = L + static_cast<std::size_t>(m) * m;
  for (int j = 0; j < m; ++j) {
    for (int i = j; i < m; ++i) {
      double value = V[i + m * j] + t2 * S[i + m * j];
      for (int k = 0; k < j; ++k) value -= L[i + m * k] * L[j + m * k];
      if (i == j) {
        if (!(value > 0.0)) return std::numeric_limits<double>::quiet_NaN();
        L[i + m * j] = std::sqrt(value);
      } else L[i + m * j] = value / L[j + m * j];
    }
  }
  // B = L^-1 T, then L^-1 T L^-T, whose squared entries sum to the trace
  for (int j = 0; j < m; ++j) for (int i = 0; i < m; ++i) {
    double value = t2 * (i >= j ? S[i + m * j] : S[j + m * i]);
    for (int k = 0; k < i; ++k) value -= L[i + m * k] * B[k + m * j];
    B[i + m * j] = value / L[i + m * i];
  }
  double total = 0.0;
  for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) {
    double value = B[i + m * j];
    for (int k = 0; k < j; ++k) value -= L[j + m * k] * B[i + m * k];
    B[i + m * j] = value / L[j + m * j];
    total += B[i + m * j] * B[i + m * j];
  }
  return total;
}

// log(h / t)
inline double log_density(double t, double trace, double rank) {
  return .5 * std::log(trace / rank) - std::log(t);
}

} // namespace jeffreys
