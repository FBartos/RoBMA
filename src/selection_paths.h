#pragma once
// Sampling paths of the dense selection normalizer, 64 at a time. The values
// are those of Event::mixture() up to rounding. Portable vectors of two doubles
// replace erfc() and qnorm(), which take nearly all of its time.
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

namespace rm::sel::paths {

typedef double Pair __attribute__((vector_size(16)));
typedef std::int64_t Bits __attribute__((vector_size(16)));

constexpr int kPairs = 32, kPaths = 2*kPairs;

[[gnu::always_inline]] inline Pair choose(Bits mask, Pair a, Pair b) {
  Bits x, y;
  std::memcpy(&x, &a, sizeof x);
  std::memcpy(&y, &b, sizeof y);
  x = (mask & x) | (~mask & y);
  Pair out;
  std::memcpy(&out, &x, sizeof out);
  return out;
}

[[gnu::always_inline]] inline Pair all(double x) { return Pair{x, x}; }

// Estrin's scheme: both halves of the coefficients at once. 'powers' has x, x^2, x^4, ...
// See `paths::sum()` for the model and derivation.
template<std::size_t First, std::size_t Count> [[gnu::always_inline]] inline Pair halves(const double* c, const Pair* powers) {
  if constexpr (Count == 1) return all(c[First]);
  else {
    constexpr int level = std::bit_width(Count - 1) - 1;
    constexpr std::size_t half = std::size_t(1) << level;
    return halves<First, half>(c, powers) + halves<First + half, Count - half>(c, powers)*powers[level];
  }
}
// See `paths::sum()` for the model and derivation.
template<std::size_t N> [[gnu::always_inline]] inline Pair polynomial(const double (&c)[N], Pair x) {
  const Pair x2 = x*x, x4 = x2*x2, x8 = x4*x4;
  const Pair powers[] = {x, x2, x4, x8, x8*x8};
  return halves<0, N>(c, powers);
}

// exp(x) for |x| < 700
// See `paths::sum()` for the model and derivation.
[[gnu::always_inline]] inline Pair exponential(Pair x) {
  constexpr double shift = 6755399441055744.0;  // 1.5*2^52
  static constexpr double c[] = {1.0, 1.0, 1.0/2, 1.0/6, 1.0/24, 1.0/120, 1.0/720, 1.0/5040, 1.0/40320,
                                 1.0/362880, 1.0/3628800, 1.0/39916800, 1.0/479001600};
  const Pair rounded = x*1.4426950408889634 + shift;
  const Pair k = rounded - shift;
  const Pair r = (x - k*0.693147180369123816490) - k*1.90821492927058770002e-10;
  Bits power;
  std::memcpy(&power, &rounded, sizeof power);
  power = (power + 1023) << 52;
  Pair scale;
  std::memcpy(&scale, &power, sizeof scale);
  return polynomial(c, r)*scale;
}

// log(x) for normal x
// See `paths::sum()` for the model and derivation.
[[gnu::always_inline]] inline Pair logarithm(Pair x) {
  static constexpr double c[] = {2.0, 2.0/3, 2.0/5, 2.0/7, 2.0/9, 2.0/11, 2.0/13, 2.0/15, 2.0/17, 2.0/19, 2.0/21};
  Bits bits;
  std::memcpy(&bits, &x, sizeof bits);
  // Exponent relative to sqrt(1/2)
  const Bits shifted = bits - std::int64_t(0x3fe6a09e667f3bcd);
  const Bits exponent = shifted & ~std::int64_t(0xfffffffffffff);
  bits -= exponent;
  Pair m;
  std::memcpy(&m, &bits, sizeof m);
  const Pair k = {static_cast<double>(exponent[0]/4503599627370496), static_cast<double>(exponent[1]/4503599627370496)};
  const Pair f = (m - 1.0)/(m + 1.0);
  return k*0.693147180369123816490 + (f*polynomial(c, f*f) + k*1.90821492927058770002e-10);
}

// Upper tail of the standard normal distribution for x >= 0
// See `paths::sum()` for the model and derivation.
[[gnu::always_inline]] inline Pair upper(Pair x) {
  static constexpr double c[] = {
    0.09441064130196894, -0.17039772154845542, 0.12437925533926353, -0.07170740733773803,
    0.030864804106313298, -0.008492095482084967, 0.0005075620751545069, 0.0006388138514064342,
    -0.00018718427083182804, -4.5554892640417344e-05, 2.864835253218763e-05, 4.631555015543092e-06,
    -4.303578840411054e-06, -8.294129430235673e-07, 6.615244789367927e-07, 2.0602260013457762e-07,
    -9.412369223644009e-08, -5.2845602685133334e-08, 9.200678989200624e-09, 1.192568322987461e-08,
    3.899789021969231e-10, -2.0206904361824695e-09, -3.708700695809419e-10, 1.8544963358123816e-10,
    5.3865259548807634e-11
  };
  x = choose(x > 37.0, all(37.0), x);  // keeps a NaN
  return exponential(-0.5*x*x)*polynomial(c, (x - 4.0)/(x + 4.0));
}

// Standard normal quantile (Wichura, 1988, AS 241); 'far' marks p < 1.4e-11,
// where another expansion is needed.
// See `paths::sum()` for the model and derivation.
[[gnu::always_inline]] inline Pair quantile(Pair p, Bits& far) {
  static constexpr double a[] = {3.3871328727963666080, 133.14166789178437745, 1971.5909503065514427, 13731.693765509461125,
                                 45921.953931549871457, 67265.770927008700853, 33430.575583588128105, 2509.0809287301226727};
  static constexpr double b[] = {1.0, 42.313330701600911252, 687.18700749205790830, 5394.1960214247511077,
                                 21213.794301586595867, 39307.895800092710610, 28729.085735721942674, 5226.4952788528545610};
  static constexpr double c[] = {1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550, 3.64784832476320460504,
                                 1.27045825245236838258, .241780725177450611770, .0227238449892691845833, 7.74545014278341407640e-4};
  static constexpr double d[] = {1.0, 2.05319162663775882187, 1.67638483018380384940, .689767334985100004550,
                                 .148103976427480074590, .0151986665636164571966, 5.47593808499534494600e-4, 1.05075007164441684324e-9};
  const Pair q = p - 0.5;
  const Pair r = 0.180625 - q*q;
  const Bits central = r >= 0.0;
  const Pair middle = q*polynomial(a, r)/polynomial(b, r);
  if (central[0] & central[1]) return middle;
  const Bits below = q < 0.0;
  const Pair square = -logarithm(choose(below, p, 1.0 - p));
  const Pair root = {std::sqrt(square[0]), std::sqrt(square[1])};
  far |= ~central & (root > 5.0);
  const Pair s = root - 1.6;
  const Pair tail = polynomial(c, s)/polynomial(d, s);
  return choose(central, middle, choose(below, -tail, tail));
}

struct Problem {
  int n = 0, cuts = 0;               // rows; cuts between different weights
  const double* lower = nullptr;     // Cholesky factor by row
  const double* region = nullptr;    // rows with a publication interval
  std::vector<double> mean, weights; // of the rows; of the bins from high to low
  std::vector<double> cut;           // by row and cut
  std::vector<const double*> centers;
};

struct Workspace {
  std::vector<Pair> z, tail, x, mass;
  std::vector<Pair> linear, product;
};

// Mean weight of the paths of the uniforms 'u' (paths by row), or a negative
// value if a path needs the general code.
// MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
// BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
// same quantities.
//' Batched Gaussian importance contributions
//'
//' Vectorized product paths for `Event::dense()` and `Event::proposal_dense()`.
//'
//' @section Model and estimand of a block of tilted paths:
//' For \eqn{X=m+Lz} in the selection direction with independent standard
//' normal innovations, the product normalizer is \eqn{E[\prod_i w(X_i)]}.
//' At 64 supplied uniform vectors sum the contributions of `Event::mixture()`
//' before averaging over points.
//'
//' @section Derivation:
//' 1. `at` stores the prefix mean divided by the conditional SD \eqn{L_{ii}}.
//'    Subtract it and the proposal shift from the scaled cuts.
//'    `masses` differences normal tails to get bin probabilities and their
//'    weighted sum \eqn{T_{ic}}. `upper` approximates \eqn{\Phi(-x)}
//'    for nonnegative \eqn{x} by a polynomial in \eqn{(x-4)/(x+4)}
//'    times \eqn{\exp(-x^2/2)}, with argument capped at 37.
//' 2. Use the descending-bin inverse in `Event::sequence()`. `quantile`
//'    approximates \eqn{\Phi^{-1}(p)} by central and tail rational functions
//'    in \eqn{0.180625-(p-1/2)^2} and
//'    \eqn{\sqrt{-\log\min(p,1-p)}-1.6}, respectively. Exempt innovations
//'    use ordinary normal quantiles. The final row is integrated.
//' 3. For each realized prefix, `linear` accumulates shifted Gaussian
//'    log ratios, `product` multiplies row totals, and `value` is the last
//'    row total (one if exempt). Sum over paths and originating centers
//'    \deqn{\sum_{k,a}\frac{\mathrm{value}_{ka}}{\sum_c\exp(\mathrm{linear}_{kac})/\mathrm{product}_{kac}}.}
//'    `exponential` reduces the argument by multiples of \eqn{\log 2}
//'    before Taylor expansion. `logarithm` uses \eqn{x=2^k m} and
//'    \eqn{\log m=2\operatorname{atanh}((m-1)/(m+1))}.
//'
//' @section What must not change:
//' The caller divides by the point count once. Flag unsupported quantiles or unsafe products so the caller can retry scalar paths.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-parity-review.R`
//' * `tests/testthat/test-maths-m2.R`
//'
//' @param p Oriented means, triangular factor, eligibility, cuts, weights and shifts.
//' @param u Uniforms by innovation and path.
//' @param w Reusable workspace.
//' @return Sum of path contributions, or a negative fallback signal.
//' @name paths::sum
//' @noRd
inline double sum(const Problem& p, const double* u, Workspace& w) {
  const int n = p.n, K = p.cuts, components = static_cast<int>(p.centers.size());
  w.z.resize(static_cast<std::size_t>(n)*kPairs);
  w.x.resize(static_cast<std::size_t>(K) + 1);
  w.tail.resize(static_cast<std::size_t>(K) + 1);
  w.mass.resize(static_cast<std::size_t>(K) + 1);
  w.linear.resize(static_cast<std::size_t>(components)*kPairs);
  w.product.resize(static_cast<std::size_t>(components)*kPairs);
  Pair at[kPairs], value[kPairs];
  Pair* x = w.x.data();
  Pair* tail = w.tail.data();
  Pair* mass = w.mass.data();
  // Masses of the bins for a mean m in SDs of the row; returns the mean weight
  auto masses = [&](const double* cut, double inverse, Pair m) {
    for (int c = 0; c < K; ++c) {
      x[c] = cut[c]*inverse - m;
      tail[c] = upper(choose(x[c] < 0.0, -x[c], x[c]));
    }
    // Between a cut 'low' and the one above it: a difference of upper tails if
    // both are positive, and of lower tails otherwise
    Pair total = all(0.0), above_tail = all(0.0);
    Bits above = Bits{-1, -1};      // the upper end is positive
    for (int c = 0; c <= K; ++c) {
      const Pair low_tail = c < K ? tail[c] : all(0.0);
      const Bits low = c < K ? Bits(x[c] > 0.0) : Bits{0, 0};
      mass[c] = choose(low, low_tail - above_tail, choose(above, 1.0 - above_tail, above_tail) - low_tail);
      total += p.weights[c]*mass[c];
      above_tail = low_tail;
      above = low;
    }
    return total;
  };
  double out = 0.0;
  for (int own = 0; own < components; ++own) {
    std::fill(w.linear.begin(), w.linear.end(), all(0.0));
    std::fill(w.product.begin(), w.product.end(), all(1.0));
    for (int k = 0; k < kPairs; ++k) value[k] = all(1.0);
    Bits bad = {0, 0};
    for (int i = 0; i < n; ++i) {
      const bool last = i == n - 1;
      if (last && !p.region[i]) break;
      const double* row = p.lower + static_cast<std::size_t>(i)*n;
      const double inverse = p.region[i] ? 1.0/row[i] : 0.0;
      const double* cut = p.cut.data() + static_cast<std::size_t>(i)*K;
      for (int k = 0; k < kPairs; ++k) at[k] = all(p.mean[i]*inverse);
      if (p.region[i]) for (int j = 0; j < i; ++j) {
        const double slope = row[j]*inverse;
        const Pair* z = &w.z[static_cast<std::size_t>(j)*kPairs];
        for (int k = 0; k < kPairs; ++k) at[k] += slope*z[k];
      }
      if (last) {
        for (int k = 0; k < kPairs; ++k) value[k] = masses(cut, inverse, at[k]);
        break;
      }
      Pair* z = &w.z[static_cast<std::size_t>(i)*kPairs];
      const double center = p.centers[own][i];
      for (int k = 0; k < kPairs; ++k) {
        Pair uniform;
        std::memcpy(&uniform, u + static_cast<std::size_t>(i)*kPaths + 2*k, sizeof uniform);
        if (!p.region[i]) {
          z[k] = center + quantile(uniform, bad);
          continue;
        }
        const Pair total = masses(cut, inverse, at[k] + center);
        w.product[static_cast<std::size_t>(own)*kPairs + k] *= total;
        // The bin of the draw, and its position there from high to low values
        Pair left = uniform*total, probability = all(0.5);
        Bits open = {-1, -1}, lower = {0, 0};
        Pair above_tail = all(0.0);
        for (int c = 0; c <= K; ++c) {
          const Pair share = p.weights[c]*mass[c];
          const Bits take = open & (left < share);
          const Pair low_tail = c < K ? tail[c] : all(0.0);
          const Bits below = c < K ? Bits(x[c] < 0.0) : Bits{-1, -1};
          const Pair part = left/share*mass[c];
          probability = choose(take, choose(below, low_tail + (mass[c] - part), above_tail + part), probability);
          lower = (take & below) | (~take & lower);
          left = choose(open & ~take, left - share, left);
          open &= ~take;
          above_tail = low_tail;
        }
        bad |= open | ~((probability > 0.0) & (probability < 1.0));
        const Pair drawn = quantile(probability, bad);
        z[k] = center + choose(lower, drawn, -drawn);
      }
      for (int c = 0; c < components; ++c) {
        const double other = p.centers[c][i];
        Pair* linear = &w.linear[static_cast<std::size_t>(c)*kPairs];
        Pair* product = &w.product[static_cast<std::size_t>(c)*kPairs];
        if (other != 0.0) for (int k = 0; k < kPairs; ++k) linear[k] += other*(z[k] - 0.5*other);
        if (c != own && p.region[i]) for (int k = 0; k < kPairs; ++k) product[k] *= masses(cut, inverse, at[k] + other);
      }
    }
    Pair sum = all(0.0);
    for (int k = 0; k < kPairs; ++k) {
      Pair density = all(0.0);
      for (int c = 0; c < components; ++c) {
        const Pair linear = w.linear[static_cast<std::size_t>(c)*kPairs + k], product = w.product[static_cast<std::size_t>(c)*kPairs + k];
        bad |= ~((product > 1e-280) & (product < 1e280) & (linear < 690.0) & (linear > -690.0));
        density += exponential(linear)/product;
      }
      bad |= ~(value[k] > 1e-280);
      sum += value[k]/density;
    }
    if (bad[0] | bad[1]) return -1.0;
    out += sum[0] + sum[1];
  }
  return out;
}

}  // namespace rm::sel::paths
