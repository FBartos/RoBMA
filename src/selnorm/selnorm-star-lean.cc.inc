// Double-precision path of the deterministic context star projection
// (cpp_selnorm_context_star_projection, behind the zplot controllers).
// Included by selnorm-mv.cc inside its anonymous namespace, after the envelope
// geometry, the Gaussian mixture evaluator and the mixture planner.
//
// The path computes the same finite rule as the original log-scale path: the
// same step normalizers P (cpp_selnorm_star_normalizers evaluates each batch
// as cpp_selnorm_step_normalizer_product evaluates the same batch of the
// log-scale path, with the routing decided once per row), the same nodes and weights, component means formed
// by the same double operations, the same raw A for every context and the same
// compression plan semantics. Products, integrals and coefficients are linear
// and in double; integrals over nodes are summed in long double. It is tried
// first and stages every output (star_lean_project); a guard, an exception or
// a failed final check returns "not available" with nothing written, and the
// original path then runs unchanged. Every new rounding source is charged to
// the returned compression error (see star_lean_coefficient_error and
// LinearCharges).



enum StarLeanStatus {
  star_lean_used = 0,
  star_lean_forced = 1,        // the caller asked for the original path
  star_lean_cached = 2,        // raw-rule cache in use
  star_lean_selection = 3,     // not a telescoped step product rule
  star_lean_weights = 4,       // a nonpositive, nonfinite or out-of-range weight
  star_lean_rule = 5,          // quadrature weights outside the double range
  star_lean_geometry = 6,      // envelope geometry unavailable
  star_lean_normalizer = 7,    // a step normalizer without a direct value
  star_lean_scale = 8,         // context scales outside the working range
  star_lean_failed = 9         // allocation, exception or a failed final check
};

// Row routes reported by the private diagnostic.
enum StarLeanRoute { star_lean_row_empty = 0, star_lean_row_plan = 1, star_lean_row_original = 2 };

// A computed coefficient below this is an underflow; its true value, after
// at most k + 8 roundings of factors no larger than one past the first normal
// intermediate, is at most star_lean_underflow_bound. The planner omits it
// under its cutoff and the original evaluator receives it as a charged zero
// (density error and omitted mass). The call-level guard keeps the largest
// context scale at or above star_lean_scale_floor, so a zeroed coefficient is
// below 2^-936 of it.
constexpr double star_lean_underflow = 0x1p-1000;
constexpr long double star_lean_underflow_bound = 0x1p-999L;
constexpr double star_lean_scale_floor = 0x1p-64;
constexpr long double star_lean_log_two = 0.693147180559945309417232121458176568L;

struct StarLeanSetup {
  int k = 0, order = 0, groups = 0;
  std::vector<EnvelopeGroupGeometry> geometry;  // static parts; means unused
  std::vector<double> weight;                   // inner rule weights in double
  std::vector<long double> weight_long;         // the same, extended
  // The normalizers are scaled by 2^-exponent, the smallest power of two at or
  // above max(omega): exact, and every scaled normalizer is at most one.
  int exponent = 0;
  double inverse_scale = 1;                     // 2^-exponent
  long double log_scale = 0;                    // exponent * log(2)
  // Each row's step-normalizer route and constants, decided once per call.
  std::vector<SelNormStarNormalizerRow> normalizer;
  int lane = 0;                                 // selnorm_tail::star_lane()
  bool fused = false;                           // the build fuses child locations
};

struct StarLeanFragment {
  // Per original row, in (context, common node, child node) order.
  std::vector<std::vector<double>> means, coefficient;
  std::vector<std::size_t> underflow;
  long double argument = 0;        // |argument| of the context scale exponential
  long double scale_error = 0;     // relative error of an own-normalizer A
  double largest_scale = 0;        // largest context scale of a collecting context
  bool collecting = false;         // some context collects components
};

struct StarLeanScratch {
  std::vector<double> location, scaled, product, gamma;
  std::vector<long double> integral_long, common_long;
};

// Relative error of a computed coefficient, in unit roundoffs u (double) and
// v (long double). The step normalizers P are the reference values; their CDF
// error is reported separately (cdf_factor_log_errors). A nonsingleton row i
// of group g at (p, q) forms
//   c = (((sigma * w_p) * RI_g(p)) * w_q) * (H_g(p, q) / P~_i(p, q)),
// P~ = P * 2^-exponent (exact), H the product of the group's P~ (|g| - 1
// roundings), I_h = sum_q w_q H_h (long-double products and sums), RI_g =
// prod_{h != g} I_h, formed as (double) R / I_g from long-double R, and sigma =
// exp(context weight - log D + (k - 1) exponent log 2) / k evaluated in long
// double. Counting each operation once: sigma's cast (u) and the double
// weights w_p, w_q (u each, plus 2v), the four products (4u), RI_g (u for the
// cast, G v, and the |h| u + (n + 4) v of every other I_h), H / P~_i
// ((|g| - 1) u + u). Altogether
//   (k + 7) u + (G (n + 5) + 8) v + |exponent error|;
// singletons and one-group rows take fewer. An own normalizer D = A adds A's
// relative error, (k + 1) u + (G (n + 5) + n + 4) v. The bound is inflated to
// cover second-order terms.
long double star_lean_coefficient_error(const StarLeanSetup &setup, long double argument,
                                        long double own_error)
{
  const long double u = std::numeric_limits<double>::epsilon() / 2.0L;
  const long double v = std::numeric_limits<long double>::epsilon() / 2.0L;
  const long double first = (setup.k + 7.0L) * u +
    (setup.groups * (setup.order + 5.0L) + 8.0L) * v + argument + own_error;
  return first < 0.5L ? first / (1.0L - 2.0L * first) : std::numeric_limits<long double>::infinity();
}

bool star_lean_location_fused();

// Eligibility that depends on the call's static inputs only (never on the z
// grid, the thread count or a context): a telescoped step product rule with
// finite positive weights whose k-fold products stay far inside the double
// range, no raw-rule cache, and quadrature weights whose products with any
// group product stay normal.
int star_lean_prepare(const std::vector<double> &covariance, int dimension,
    const double *selection_se, const SelNormCovarianceEnvelope &envelope,
    const double *omega, const SelNormKernelData &selection, const double *means,
    int contexts, const double *log_weights, int order, const double *cached_rules,
    const double *saved_rules, StarLeanSetup *setup)
{
  if (cached_rules != nullptr || saved_rules != nullptr) return star_lean_cached;
  if (!selection.trusted_step_partition || !selection.telescope_probabilities ||
      selection.n_bins < 1 || !(selection.effect_sign == 1 || selection.effect_sign == -1) ||
      dimension < 1 || order < 1) return star_lean_selection;
  double smallest = std::numeric_limits<double>::infinity(), largest = 0;
  for (int bin = 0; bin < selection.n_bins; ++bin) {
    if (!std::isfinite(omega[bin]) || !(omega[bin] > 0)) return star_lean_weights;
    smallest = std::min(smallest, omega[bin]);
    largest = std::max(largest, omega[bin]);
  }
  // The scale 2^exponent: frexp's exponent, one less when max(omega) is itself
  // a power of two.
  int exponent = 0;
  if (std::frexp(largest, &exponent) == 0.5) --exponent;
  // A scaled normalizer is at least smallest * 2^-exponent, 2^-spread.
  const double spread = exponent - std::log2(smallest);
  // The same k-fold product range as the double node products of the
  // likelihood ladders (SelNormDoubleProducts), for the largest and smallest
  // weight, and k-fold scaled products above 2^-600.
  const double k = dimension;
  if (k * std::max(std::fabs(std::log2(smallest)), std::fabs(std::log2(largest))) > 960 ||
      k * spread > 600) return star_lean_weights;
  setup->k = dimension;
  setup->order = order;
  setup->exponent = exponent;
  setup->inverse_scale = std::ldexp(1.0, -exponent);
  setup->log_scale = exponent * star_lean_log_two;
  setup->weight.resize(order);
  setup->weight_long.resize(order);
  long double total = 0;
  double minimum = std::numeric_limits<double>::infinity();
  for (int node = 0; node < order; ++node) {
    if (!std::isfinite(log_weights[node])) return star_lean_rule;
    setup->weight_long[node] = std::exp(static_cast<long double>(log_weights[node]));
    setup->weight[node] = static_cast<double>(setup->weight_long[node]);
    if (!std::isnormal(setup->weight[node])) return star_lean_rule;
    minimum = std::min(minimum, setup->weight[node]);
    total += setup->weight_long[node];
  }
  // The weights sum to at most one (up to rounding), so no product of a
  // weight, an integral and a scaled product exceeds one: every intermediate
  // of a coefficient is at least the coefficient itself. Any weight times any
  // k-fold scaled product stays above 2^-900.
  if (!(total <= 1 + 0x1p-20L) || !(total >= 0.5L) ||
      k * spread - std::log2(minimum) > 900) return star_lean_rule;
  std::vector<double> mean(dimension);
  for (int row = 0; row < dimension; ++row) mean[row] = means[static_cast<std::size_t>(contexts) * row];
  if (!prepare_envelope_geometry(covariance, mean.data(), selection_se, dimension,
      envelope, false, &setup->geometry)) return star_lean_geometry;
  setup->groups = static_cast<int>(setup->geometry.size());
  // The rows' normalizer routes: a route without direct values declines at
  // the row's first batch, as the per-batch routing did.
  static const bool fused = star_lean_location_fused();
  setup->fused = fused;
  setup->lane = selnorm_tail::star_lane();
  setup->normalizer.resize(dimension);
  for (const EnvelopeGroupGeometry &group : setup->geometry) {
    for (std::size_t member = 0; member < group.row_index.size(); ++member) {
      const int row = group.row_index[member];
      cpp_selnorm_star_normalizer_row(group.residual_sd[member], group.selection_se[member], omega, selection,
        setup->lane, &setup->normalizer[row]);
    }
  }
  return star_lean_used;
}


// location[i] = base + loading * (nodes[i] + 0.0), the conditional node means of
// the log-scale path, in its expression form (cluster_rule_log_integral in
// selnorm-mv.cc, this translation unit). The scalar lane writes that expression
// without a rounding barrier, so a build that contracts it into a fused
// multiply-add (GCC's -ffp-contract=fast with FMA in the target, as on
// x86-64-v3 or AArch64, or clang's default contraction within an expression
// on AArch64) fuses it exactly as it fuses the original path. The vector lanes
// follow the scalar lane of this build: star_lean_location_fused() evaluates
// the same expression, kept out of line, on operands whose fused and separately
// rounded results differ.
#if defined(__GNUC__)
__attribute__((noinline))
#endif
double star_lean_location(double base, double loading, double node)
{
  return base + loading * (node + 0.0);
}

// The operands pass through volatile objects, so the compiler cannot evaluate
// the call itself: (1 + 2^-30)^2 = 1 + 2^-29 + 2^-60 rounds to 1 + 2^-29, so the
// separately rounded result is 0 and the fused one 2^-60.
bool star_lean_location_fused()
{
  volatile double base = -(1.0 + 0x1p-29), loading = 1.0 + 0x1p-30, node = 1.0 + 0x1p-30;
  return star_lean_location(base, loading, node) != 0.0;
}

// The shared kernel bodies (selnorm-star-kernel.cc.inc), once per lane.
namespace star_scalar {
#define SELNORM_STAR_LANE selnorm_star_lanes::Scalar
#define SELNORM_STAR_TARGET
#include "selnorm-star-kernel.cc.inc"
#undef SELNORM_STAR_TARGET
#undef SELNORM_STAR_LANE
}
#if SELNORM_STAR_HAS_X86
namespace star_avx2 {
#define SELNORM_STAR_LANE selnorm_star_lanes::Avx2
#define SELNORM_STAR_TARGET SELNORM_STAR_AVX2_TARGET
#include "selnorm-star-kernel.cc.inc"
#undef SELNORM_STAR_TARGET
#undef SELNORM_STAR_LANE
}
#endif
#if SELNORM_STAR_HAS_AVX512
namespace star_avx512 {
#define SELNORM_STAR_LANE selnorm_star_lanes::Avx512
#define SELNORM_STAR_TARGET SELNORM_STAR_AVX512_TARGET
#include "selnorm-star-kernel.cc.inc"
#undef SELNORM_STAR_TARGET
#undef SELNORM_STAR_LANE
}
#endif
#if SELNORM_STAR_HAS_NEON
namespace star_neon {
#define SELNORM_STAR_LANE selnorm_star_lanes::Neon
#define SELNORM_STAR_TARGET SELNORM_STAR_NEON_TARGET
#include "selnorm-star-kernel.cc.inc"
#undef SELNORM_STAR_TARGET
#undef SELNORM_STAR_LANE
}
#endif

// grid_group of the given lane (selnorm_tail::star_lane()); `executed` as there.
int star_lean_grid_group(int lane, const double *z, const double *weight, int first, int last,
    double sei, double center, double sd, const double *coefficient, double *accum, int *pending,
    double *scores, unsigned *executed = nullptr)
{
#if SELNORM_STAR_HAS_AVX512
  if (lane == 2) return star_avx512::grid_group(z, weight, first, last, sei, center, sd, coefficient, accum, pending,
    scores, executed);
#endif
#if SELNORM_STAR_HAS_X86
  if (lane == 1) return star_avx2::grid_group(z, weight, first, last, sei, center, sd, coefficient, accum, pending,
    scores, executed);
#elif SELNORM_STAR_HAS_NEON
  if (lane == 3) return star_neon::grid_group(z, weight, first, last, sei, center, sd, coefficient, accum, pending,
    scores, executed);
#else
  (void) lane;
#endif
  return star_scalar::grid_group(z, weight, first, last, sei, center, sd, coefficient, accum, pending,
    scores, executed);
}

// emit of the given lane; `executed` as in star_lean_grid_group.
std::size_t star_lean_emit(int lane, const double *scale, const double *product, const double *factor,
    std::size_t count, double *target, unsigned *executed = nullptr)
{
#if SELNORM_STAR_HAS_AVX512
  if (lane == 2) return star_avx512::emit(scale, product, factor, count, star_lean_underflow, target, executed);
#endif
#if SELNORM_STAR_HAS_X86
  if (lane == 1) return star_avx2::emit(scale, product, factor, count, star_lean_underflow, target, executed);
#elif SELNORM_STAR_HAS_NEON
  if (lane == 3) return star_neon::emit(scale, product, factor, count, star_lean_underflow, target, executed);
#else
  (void) lane;
#endif
  return star_scalar::emit(scale, product, factor, count, star_lean_underflow, target, executed);
}

// Standard-normal ordinates at affine scores in the given lane: t[i] =
// fma(z[i], scale, -center) / sd (the lane's fma: hardware in the vector
// lanes, std::fma in the scalar lane, which MinGW's software fma does not
// round correctly), and ordinate[i] = exp(-t[i]^2/2). Within |t| <= tail_cut
// every lane keeps the relative error within 16 unit roundoffs (Cephes
// exponential, compensated or split square); beyond it the library
// exponential takes over, whose result is below 2^-1014 there. `executed` as
// in star_lean_grid_group.
void star_lean_ordinates(int lane, const double *z, std::size_t count, double scale, double center, double sd,
    double *t, double *ordinate, unsigned *executed = nullptr)
{
#if SELNORM_STAR_HAS_AVX512
  if (lane == 2) {
    star_avx512::ordinates(z, count, scale, center, sd, t, ordinate, executed);
  } else
#endif
#if SELNORM_STAR_HAS_X86
  if (lane == 1) {
    star_avx2::ordinates(z, count, scale, center, sd, t, ordinate, executed);
  } else
#elif SELNORM_STAR_HAS_NEON
  if (lane == 3) {
    star_neon::ordinates(z, count, scale, center, sd, t, ordinate, executed);
  } else
#else
  (void) lane;
#endif
  {
    star_scalar::ordinates(z, count, scale, center, sd, t, ordinate, executed);
  }
  for (std::size_t i = 0; i < count; ++i) {
    if (!(std::fabs(t[i]) <= selnorm_tail::tail_cut)) ordinate[i] = std::exp(-0.5 * t[i] * t[i]);
  }
}

// Stores components [0, count) of one segment of a row (a context's row, or a
// row and common node) with their locations.
void star_lean_store(const StarLeanSetup &setup, int row, const double *gamma, const double *product,
    const double *scaled, const double *location, std::size_t count, StarLeanFragment *out)
{
  out->means[row].insert(out->means[row].end(), location, location + count);
  std::vector<double> &target = out->coefficient[row];
  const std::size_t start = target.size();
  target.resize(start + count);
  out->underflow[row] += star_lean_emit(setup.lane, gamma, product, scaled, count, target.data() + start);
}

// The same for an absorbed singleton's component, whose coefficient is beta.
void star_lean_store_single(int row, double beta, double location, StarLeanFragment *out)
{
  out->means[row].push_back(location);
  double value = beta;
  if (!(value >= star_lean_underflow)) {
    value = 0;
    ++out->underflow[row];
  }
  out->coefficient[row].push_back(value);
}

// One context: raw A (always) and, when `collect`, the components of every
// row in the original order of the log-scale path.
int star_lean_context(const StarLeanSetup &setup, const double *means, int contexts,
    int context, const double *omega, const SelNormKernelData &selection,
    const double *nodes, const double *log_normalizers, double context_log_weight,
    bool collect, StarLeanScratch &scratch, StarLeanFragment *out, double *local,
    const SelNormStarNodeCache::Entry *read, SelNormStarNodeCache::Entry *write)
{
  const int k = setup.k, n = setup.order, G = setup.groups;
  const std::size_t N = static_cast<std::size_t>(n);
  const auto mean_of = [&](int row) { return means[context + static_cast<std::size_t>(contexts) * row]; };
  scratch.location.resize(N);
  // The context scale; an own normalizer needs A first.
  const auto scale = [&](long double log_A, long double A_error, double *sigma) {
    const long double log_D = log_normalizers == nullptr ? log_A :
      static_cast<long double>(log_normalizers[context]);
    if (!std::isfinite(log_D)) return false;
    const long double argument = static_cast<long double>(context_log_weight) - log_D +
      (k - 1) * setup.log_scale - std::log(static_cast<long double>(k));
    const long double value = std::exp(argument);
    *sigma = static_cast<double>(value);
    if (!std::isfinite(*sigma) || *sigma > 0x1p1000) return false;
    const long double v = std::numeric_limits<long double>::epsilon() / 2.0L;
    // Exponent error: four long-double additions of terms no larger than
    // their magnitudes, the long-double logarithms and the exponential.
    out->argument = std::max(out->argument, v * (4.0L * (std::fabs(static_cast<long double>(context_log_weight)) +
      std::fabs(log_D) + (k - 1) * std::fabs(setup.log_scale) + std::log(static_cast<long double>(k))) + 8.0L));
    if (log_normalizers == nullptr) out->scale_error = std::max(out->scale_error, A_error);
    out->largest_scale = std::max(out->largest_scale, *sigma);
    out->collecting = true;
    return true;
  };
  const long double u = std::numeric_limits<double>::epsilon() / 2.0L;
  const long double v = std::numeric_limits<long double>::epsilon() / 2.0L;
  // Own-normalizer A: see star_lean_coefficient_error.
  const long double A_error = (k + 1.0L) * u + (G * (n + 5.0L) + n + 4.0L) * v;

  if (G == 1) {
    const EnvelopeGroupGeometry &group = setup.geometry[0];
    const int size = static_cast<int>(group.row_index.size());
    scratch.scaled.resize(static_cast<std::size_t>(size) * N);
    scratch.location.resize(static_cast<std::size_t>(size) * N);
    long double A = 0;
    if (read != nullptr) {
      // The node work of an earlier mass-only call with the same inputs; the
      // child locations in the expression the normalizer kernel uses.
      scratch.scaled.assign(read->scaled[context].begin(), read->scaled[context].end());
      scratch.product.assign(read->product[context].begin(), read->product[context].end());
      A = read->raw[context];
      for (int member = 0; collect && member < size; ++member) {
        const double m = mean_of(group.row_index[member]), loading = group.loading[member];
        double *location = scratch.location.data() + static_cast<std::size_t>(member) * N;
        for (int q = 0; q < n; ++q) location[q] = m + loading * (nodes[q] + 0.0);
      }
    } else {
      scratch.product.assign(N, 1.0);
      for (int member = 0; member < size; ++member) {
        const int row = group.row_index[member];
        const double m = mean_of(row), loading = group.loading[member];
        double *location = scratch.location.data() + static_cast<std::size_t>(member) * N;
        double *scaled = scratch.scaled.data() + static_cast<std::size_t>(member) * N;
        if (!cpp_selnorm_star_normalizers(setup.normalizer[row], nodes, m, loading, setup.fused, N,
            setup.inverse_scale, location, scaled, scratch.product.data())) return star_lean_normalizer;
      }
      for (int q = 0; q < n; ++q) A += setup.weight_long[q] * static_cast<long double>(scratch.product[q]);
      if (write != nullptr) {
        write->scaled[context] = scratch.scaled;
        write->product[context] = scratch.product;
        write->raw[context] = A;
      }
    }
    if (!(A > 0) || !std::isfinite(A)) return star_lean_normalizer;
    const long double log_tilde = std::log(A);
    *local = static_cast<double>(k * setup.log_scale + log_tilde);
    if (!collect) return star_lean_used;
    double sigma = 0;
    if (!scale(log_tilde + k * setup.log_scale, A_error, &sigma)) return star_lean_scale;
    scratch.gamma.resize(N);
    for (int q = 0; q < n; ++q) scratch.gamma[q] = sigma * setup.weight[q];
    for (int member = 0; member < size; ++member) {
      const std::size_t at = static_cast<std::size_t>(member) * N;
      star_lean_store(setup, group.row_index[member], scratch.gamma.data(), scratch.product.data(),
        scratch.scaled.data() + at, scratch.location.data() + at, N, out);
    }
    return star_lean_used;
  }

  // Several groups: a common axis p and one child axis q per nonsingleton
  // group; an absorbed singleton depends on p only.
  scratch.integral_long.assign(static_cast<std::size_t>(G) * N, 0.0L);
  std::size_t scaled_size = 0, product_size = 0;
  std::vector<std::size_t> scaled_offset(k, 0), product_offset(G, 0);
  for (int g = 0; g < G; ++g) {
    const EnvelopeGroupGeometry &group = setup.geometry[g];
    if (group.singleton_child) {
      scaled_offset[group.row_index[0]] = scaled_size;
      scaled_size += N;
      continue;
    }
    // Every (p, q) of a row is kept for emission.
    const std::size_t block = N * N;
    for (int row : group.row_index) { scaled_offset[row] = scaled_size; scaled_size += block; }
    product_offset[g] = product_size;
    product_size += block;
  }
  scratch.scaled.resize(scaled_size);
  scratch.location.resize(scaled_size);
  scratch.product.resize(product_size);
  long double A = 0;
  if (read != nullptr) {
    // The node work of an earlier mass-only call with the same inputs; the
    // child locations in the expressions the normalizer loops below use.
    scratch.scaled.assign(read->scaled[context].begin(), read->scaled[context].end());
    scratch.product.assign(read->product[context].begin(), read->product[context].end());
    scratch.integral_long.assign(read->integral[context].begin(), read->integral[context].end());
    scratch.common_long.assign(read->common[context].begin(), read->common[context].end());
    A = read->raw[context];
    for (int g = 0; collect && g < G; ++g) {
      const EnvelopeGroupGeometry &group = setup.geometry[g];
      for (std::size_t member = 0; member < group.row_index.size(); ++member) {
        const int row = group.row_index[member];
        double *location = scratch.location.data() + scaled_offset[row];
        if (group.singleton_child) {
          for (int p = 0; p < n; ++p) location[p] = mean_of(row) + group.common_loading[0] * nodes[p];
          continue;
        }
        for (int p = 0; p < n; ++p) {
          const double base = mean_of(row) + group.common_loading[member] * nodes[p];
          double *block = location + static_cast<std::size_t>(p) * N;
          for (int q = 0; q < n; ++q) block[q] = base + group.loading[member] * (nodes[q] + 0.0);
        }
      }
    }
  } else {
    for (int g = 0; g < G; ++g) {
      const EnvelopeGroupGeometry &group = setup.geometry[g];
      if (!group.singleton_child) continue;
      const int row = group.row_index[0];
      double *location = scratch.location.data() + scaled_offset[row];
      const double m = mean_of(row);
      for (int p = 0; p < n; ++p) location[p] = m + group.common_loading[0] * nodes[p];
      double *scaled = scratch.scaled.data() + scaled_offset[row];
      if (!cpp_selnorm_star_normalizers(setup.normalizer[row], nullptr, 0.0, 0.0, setup.fused, N,
          setup.inverse_scale, location, scaled, nullptr)) return star_lean_normalizer;
      for (int p = 0; p < n; ++p) scratch.integral_long[g * N + p] = scaled[p];
    }
    for (int g = 0; g < G; ++g) {
      const EnvelopeGroupGeometry &group = setup.geometry[g];
      if (group.singleton_child) continue;
      const int size = static_cast<int>(group.row_index.size());
      double *product = scratch.product.data() + product_offset[g];
      std::fill_n(product, N * N, 1.0);
      for (int member = 0; member < size; ++member) {
        const int row = group.row_index[member];
        double *location = scratch.location.data() + scaled_offset[row];
        double *scaled = scratch.scaled.data() + scaled_offset[row];
        for (int p = 0; p < n; ++p) {
          // The log-scale path forms the conditional mean first, then the child
          // shift, and routes the step normalizers of each common node as one
          // batch (a failing batch check moves only that batch to the per-node
          // form), so each common node is one call here too.
          const double base = mean_of(row) + group.common_loading[member] * nodes[p];
          // The products over the group's rows, in row order, at every (p, q).
          const std::size_t at = static_cast<std::size_t>(p) * N;
          if (!cpp_selnorm_star_normalizers(setup.normalizer[row], nodes, base, group.loading[member],
              setup.fused, N, setup.inverse_scale, location + at, scaled + at, product + at)) {
            return star_lean_normalizer;
          }
        }
      }
      for (int p = 0; p < n; ++p) {
        const double *row_product = product + static_cast<std::size_t>(p) * N;
        long double integral = 0;
        for (int q = 0; q < n; ++q) integral += setup.weight_long[q] * static_cast<long double>(row_product[q]);
        scratch.integral_long[g * N + p] = integral;
      }
    }
    scratch.common_long.assign(N, 1.0L);
    for (int p = 0; p < n; ++p) {
      for (int g = 0; g < G; ++g) scratch.common_long[p] *= scratch.integral_long[g * N + p];
      A += setup.weight_long[p] * scratch.common_long[p];
    }
    if (write != nullptr) {
      write->scaled[context] = scratch.scaled;
      write->product[context] = scratch.product;
      write->integral[context] = scratch.integral_long;
      write->common[context] = scratch.common_long;
      write->raw[context] = A;
    }
  }
  if (!(A > 0) || !std::isfinite(A)) return star_lean_normalizer;
  const long double log_tilde = std::log(A);
  *local = static_cast<double>(k * setup.log_scale + log_tilde);
  if (!collect) return star_lean_used;
  double sigma = 0;
  if (!scale(log_tilde + k * setup.log_scale, A_error, &sigma)) return star_lean_scale;
  scratch.gamma.resize(N);
  for (int g = 0; g < G; ++g) {
    const EnvelopeGroupGeometry &group = setup.geometry[g];
    const int size = static_cast<int>(group.row_index.size());
    for (int p = 0; p < n; ++p) {
      const double others = static_cast<double>(scratch.common_long[p] / scratch.integral_long[g * N + p]);
      const double beta = (sigma * setup.weight[p]) * others;
      if (group.singleton_child) {
        const int row = group.row_index[0];
        star_lean_store_single(row, beta, scratch.location[scaled_offset[row] + p], out);
        continue;
      }
      for (int q = 0; q < n; ++q) scratch.gamma[q] = beta * setup.weight[q];
      const std::size_t at = static_cast<std::size_t>(p) * N;
      const double *product = scratch.product.data() + product_offset[g] + at;
      for (int member = 0; member < size; ++member) {
        const int row = group.row_index[member];
        star_lean_store(setup, row, scratch.gamma.data(), product, scratch.scaled.data() + scaled_offset[row] + at,
          scratch.location.data() + scaled_offset[row] + at, N, out);
      }
    }
  }
  return star_lean_used;
}

struct StarLeanRow {
  const double *mean = nullptr, *coefficient = nullptr;
  std::size_t count = 0, underflow = 0;
  double sd = 0, sei = 0;
};

struct StarLeanGrid {
  bool sorted = false;
  int lane = 0;  // the call's star lane (StarLeanSetup::lane)
  long double coefficient_error = 0, polynomial_point = 0, exact_point = 0;
};

struct StarLeanRowScratch {
  std::vector<double> t, ordinate, logs, accum;
  std::vector<int> pending;
  SelNormLinearPlanScratch planner;
  SelNormMixtureCompression plan;
};

// The grid of a projection: points, grid weights (checked as the original
// workspace checks them), their maximum and the row buffer. The original
// evaluator's workspace (Gaussian recurrence, log weights) is built from the
// same grid and weights only when a row first needs it.
struct StarLeanGridWorkspace {
  const double *z;
  int size;
  std::vector<double> weight;
  double maximum_weight = 0.0;
  std::vector<long double> row_density;
  std::optional<SelNormMixtureProjectionWorkspace> original;

  StarLeanGridWorkspace(const double *grid, int length, const double *omega_on_grid)
    : z(grid), size(SelNormMixtureProjectionWorkspace::checked_size(grid, length, omega_on_grid)),
      weight(size), row_density(size)
  {
    for (int point = 0; point < size; ++point) {
      if (!std::isfinite(z[point]) || !std::isfinite(omega_on_grid[point]) ||
          omega_on_grid[point] < 0.0) {
        throw std::invalid_argument("Gaussian mixture grid and step weights are invalid.");
      }
      weight[point] = omega_on_grid[point];
      maximum_weight = std::max(maximum_weight, weight[point]);
    }
  }

  // Worker copy: same grid and weights, its own buffers.
  StarLeanGridWorkspace(const StarLeanGridWorkspace &other)
    : StarLeanGridWorkspace(other.z, other.size, other.weight.data()) {}
  StarLeanGridWorkspace &operator=(const StarLeanGridWorkspace &) = delete;

  SelNormMixtureProjectionWorkspace &full()
  {
    if (!original) original.emplace(z, size, weight.data());
    return *original;
  }
};


// One row: the linear plan and its double evaluation, or (planner refusal,
// zero allowance, a grid below 16 points) the original evaluator of the row
// from the logarithms of its coefficients. Either way the whole row uses one
// evaluator, returned as its route; the caller reduces rows in their original
// order.
int star_lean_row(const StarLeanRow &row, double compression_allowance,
    long double row_allowance, const StarLeanGrid &grid,
    StarLeanGridWorkspace &workspace, StarLeanRowScratch &scratch,
    long double &error, long double &omitted_mass)
{
  using namespace selnorm_mixture_compression_detail;
  error = 0.0L;
  omitted_mass = 0.0L;
  const int size = workspace.size;
  SelNormMixtureCompression &plan = scratch.plan;
  double scale = 0;
  const bool grouped = compression_allowance > 0.0 && size >= 16 &&
    selnorm_compress_gaussian_mixture_linear(row.mean, row.coefficient, row.count, row.sd,
      row_allowance / row.sei, grid.coefficient_error, star_lean_underflow_bound,
      grid.polynomial_point, grid.exact_point, grid.lane, &plan, &scale, scratch.planner);
  if (!grouped) {
    // The original evaluator receives log coefficients: a log and its
    // exponential add (|log c| + 2) u to each coefficient's relative error, and
    // an underflowed zero drops at most star_lean_underflow_bound of
    // coefficient, charged to the density error and the omitted mass.
    scratch.logs.resize(row.count);
    long double total = 0, largest_log = 0;
    for (std::size_t i = 0; i < row.count; ++i) {
      const double c = row.coefficient[i];
      scratch.logs[i] = c > 0 ? std::log(c) : -std::numeric_limits<double>::infinity();
      if (c > 0) {
        total += c;
        largest_log = std::max(largest_log, std::fabs(static_cast<long double>(scratch.logs[i])));
      }
    }
    SelNormGaussianMixtureRow original = {row.mean, scratch.logs.data(), row.count, row.sd, row.sei};
    SelNormMixtureProjectionWorkspace &full = workspace.full();
    selnorm_evaluate_gaussian_mixture_row(original, compression_allowance, row_allowance,
      full, error, omitted_mass);
    std::copy(full.row_density.begin(), full.row_density.end(), workspace.row_density.begin());
    const long double u = std::numeric_limits<double>::epsilon() / 2.0L;
    const long double relative = grid.coefficient_error + (largest_log + 2) * u;
    const long double dropped = round_up(static_cast<long double>(row.underflow) * star_lean_underflow_bound);
    const long double height = round_up(phi_zero / row.sd * row.sei * workspace.maximum_weight);
    const long double charge = round_up(round_up(relative * round_up(total) + dropped) * height);
    if (charge > 0) error = round_up(error + charge);
    if (dropped > 0) omitted_mass = round_up(omitted_mass + dropped);
    return star_lean_row_original;
  }
  omitted_mass = plan.input_omission_mass;
  error = plan.absolute_error * row.sei * workspace.maximum_weight;
  // Polynomial and singleton values accumulate in double (the planner charges
  // that sum); long-double Horner values and original-component sums in the
  // row's long-double buffer, as the original evaluator does. Every term is
  // accumulated without the grid weight, which is common to the point.
  std::vector<long double> &density = workspace.row_density;
  std::fill(density.begin(), density.end(), 0.0L);
  if (plan.groups.empty()) return star_lean_row_plan;
  const double *z = workspace.z;
  const double *weight = workspace.weight.data();
  scratch.t.resize(size);
  scratch.ordinate.resize(size);
  scratch.accum.assign(size, 0.0);
  scratch.pending.resize(size);
  double *accum = scratch.accum.data();
  // The planner's weights: coefficient times the rounded reciprocal of the scale.
  const double inverse_scale = 1.0 / scale;
  // t as the original evaluator forms it for its tail and polynomial decisions.
  const auto score = [&](int point, double center) {
    return static_cast<long double>(selnorm_fma(z[point], row.sei, -center)) / row.sd;
  };
  const auto beyond = [](SelNormGaussianMomentGroup const &group, long double t) {
    long double distance = 0;
    if (t < group.minimum_offset) distance = group.minimum_offset - t;
    else if (t > group.maximum_offset) distance = t - group.maximum_offset;
    return distance > group.tail_radius;
  };
  const auto ordinate_at = [&](int point, double center) {
    double t = 0, ordinate = 0;
    star_lean_ordinates(grid.lane, z + point, 1, row.sei, center, row.sd, &t, &ordinate);
    return ordinate;
  };
  // Original components of a group at one point, in scaled units.
  const auto exact = [&](SelNormGaussianMomentGroup const &group, int point) {
    long double sum = 0;
    for (std::size_t index = group.source_begin; index < group.source_begin + group.source_count; ++index) {
      const std::size_t original = plan.source_index[index];
      sum += (row.coefficient[original] * inverse_scale) * ordinate_at(point, row.mean[original]);
    }
    return sum;
  };
  // A point the grid kernel listed: selnorm_gaussian_moment_point omits it
  // within the planned tail bound or evaluates the polynomial (double or long
  // double Horner); otherwise the original components.
  const auto declined = [&](SelNormGaussianMomentGroup const &group, int point) {
    long double polynomial = 0.0L;
    const SelNormGaussianMomentPoint action =
      selnorm_gaussian_moment_point(group, score(point, group.mean), &polynomial);
    if (action == SelNormGaussianMomentPoint::omitted) return;
    if (action == SelNormGaussianMomentPoint::polynomial) {
      const long double value = polynomial * ordinate_at(point, group.mean);
      if (value > 0.0L && std::isfinite(value)) {
        density[point] += value;
        return;
      }
    }
    density[point] += exact(group, point);
  };
  const int lane = grid.lane;
  for (SelNormGaussianMomentGroup const &group : plan.groups) {
    if (group.source_count == 1) {
      // Singletons use their original coefficient at every weighted point.
      const std::size_t original = plan.source_index[group.source_begin];
      const double coefficient = row.coefficient[original] * inverse_scale;
      star_lean_ordinates(lane, z, size, row.sei, row.mean[original], row.sd,
        scratch.t.data(), scratch.ordinate.data());
      for (int point = 0; point < size; ++point) {
        if (weight[point] > 0.0) accum[point] += coefficient * scratch.ordinate[point];
      }
      continue;
    }
    if (group.omit_all) continue;
    // On a nondecreasing grid t is monotone, so the points the tail radius
    // keeps form one interval: find it with the original decision itself.
    int first = 0, last = size;
    if (grid.sorted) {
      // Both decisions are monotone in the point. A double estimate of each
      // boundary is moved to the exact one with the original decision.
      const auto left_out = [&](int point) {
        const long double t = score(point, group.mean);
        return t < group.minimum_offset && beyond(group, t);
      };
      const auto right_out = [&](int point) {
        const long double t = score(point, group.mean);
        return t > group.maximum_offset && beyond(group, t);
      };
      const auto estimate = [&](long double t) {
        const double location = static_cast<double>((t * row.sd + group.mean) / row.sei);
        if (!(location > z[0])) return 0;
        if (!(location <= z[size - 1])) return size;
        return static_cast<int>(std::lower_bound(z, z + size, location) - z);
      };
      first = std::isfinite(group.tail_radius) ?
        estimate(group.minimum_offset - group.tail_radius) : 0;
      while (first > 0 && !left_out(first - 1)) --first;
      while (first < size && left_out(first)) ++first;
      last = std::isfinite(group.tail_radius) ?
        estimate(group.maximum_offset + group.tail_radius) : size;
      if (last < first) last = first;
      while (last < size && !right_out(last)) ++last;
      while (last > first && right_out(last - 1)) --last;
    }
    if (first >= last) continue;
    if (grid.sorted && group.double_safe && !group.constant) {
      int *pending = scratch.pending.data();
      const int count = star_lean_grid_group(lane, z, weight, first, last, row.sei, group.mean, row.sd,
        group.coefficient.data(), accum, pending, scratch.t.data());
      for (int index = 0; index < count; ++index) declined(group, pending[index]);
      continue;
    }
    for (int point = first; point < last; ++point) {
      if (!(weight[point] > 0.0)) continue;
      if (!grid.sorted && beyond(group, score(point, group.mean))) continue;
      if (group.constant) {
        double t = 0, ordinate = 0;
        star_lean_ordinates(lane, z + point, 1, row.sei, group.mean, row.sd, &t, &ordinate);
        const bool ordinary = group.double_safe && std::isfinite(t) && (t == 0 || std::isnormal(t));
        if (ordinary) accum[point] += group.coefficient[0] * ordinate;
        else density[point] += group.coefficient_long[0] * ordinate;
        continue;
      }
      if (group.double_safe) {
        int pending = 0;
        double score = 0;
        if (star_lean_grid_group(lane, z, weight, point, point + 1, row.sei, group.mean, row.sd,
            group.coefficient.data(), accum, &pending, &score) == 0) continue;
      }
      declined(group, point);
    }
  }
  // Scaled units to the row's density: largest coefficient, SE Jacobian,
  // 1/sqrt(2 pi) and the point's grid weight, formed and applied in long
  // double, so a term is lost only below the smallest normal double in scaled
  // units. A point evaluates at most one term per retained component (a
  // group's polynomial or its components), each with an absolute error below
  // that smallest normal when it underflows; that is charged here.
  const long double factor = static_cast<long double>(scale) * row.sei / row.sd * phi_zero;
  for (int point = 0; point < size; ++point) {
    density[point] = (density[point] + accum[point]) * (factor * weight[point]);
  }
  const long double terms = static_cast<long double>(plan.source_index.size());
  const long double floor_charge = round_up(round_up(terms * std::numeric_limits<double>::min()) *
    round_up(factor * workspace.maximum_weight));
  if (floor_charge > 0) error = round_up(error + floor_charge);
  return star_lean_row_plan;
}

// The original row loop of selnorm_evaluate_gaussian_mixtures with the
// double-precision row: threaded rows, reduced in their original order.
void star_lean_evaluate_rows(std::vector<StarLeanRow> const &rows, double compression_allowance,
    StarLeanGrid const &grid, StarLeanGridWorkspace &workspace,
    std::vector<long double> &density, long double &absolute_error,
    long double &input_omitted_mass, std::vector<int> &route, int threads)
{
  if (!std::isfinite(compression_allowance) || compression_allowance < 0.0) {
    throw std::invalid_argument("Gaussian mixture compression allowance is invalid.");
  }
  for (StarLeanRow const &row : rows) {
    if (!(row.sd > 0.0) || !std::isfinite(row.sd) || !(row.sei > 0.0) || !std::isfinite(row.sei) ||
        (row.count > 0 && (row.mean == nullptr || row.coefficient == nullptr))) {
      throw std::invalid_argument("Gaussian mixture row parameters are invalid.");
    }
  }
  density.assign(workspace.size, 0.0L);
  absolute_error = 0.0L;
  input_omitted_mass = 0.0L;
  route.assign(rows.size(), star_lean_row_empty);
  if (rows.empty() || !(workspace.maximum_weight > 0.0)) return;
  const long double row_allowance = static_cast<long double>(compression_allowance) /
    (static_cast<long double>(rows.size()) * workspace.maximum_weight);
  const int count = static_cast<int>(rows.size());
  const int workers = threads > 1 && count > 1 ? std::min(threads, count) : 1;
  std::vector<long double> row_error(rows.size(), 0.0L), row_omitted(rows.size(), 0.0L);
  std::vector<std::vector<long double>> row_density(rows.size());
  const auto evaluate = [&](int index, StarLeanGridWorkspace &scratch,
                            StarLeanRowScratch &buffers) {
    if (rows[index].count == 0) return;
    route[index] = star_lean_row(rows[index], compression_allowance, row_allowance, grid, scratch,
      buffers, row_error[index], row_omitted[index]);
    row_density[index] = scratch.row_density;
  };
  if (workers <= 1) {
    // Serial rows accumulate straight into the output, as before.
    StarLeanRowScratch buffers;
    for (int index = 0; index < count; ++index) {
      if (rows[index].count == 0) continue;
      route[index] = star_lean_row(rows[index], compression_allowance, row_allowance, grid, workspace,
        buffers, row_error[index], row_omitted[index]);
      if (row_omitted[index] > 0) {
        input_omitted_mass = selnorm_mixture_compression_detail::round_up(
          input_omitted_mass + row_omitted[index]);
      }
      if (row_error[index] > 0) {
        absolute_error = selnorm_mixture_compression_detail::round_up(
          absolute_error + row_error[index]);
      }
      for (int point = 0; point < workspace.size; ++point) density[point] += workspace.row_density[point];
    }
    return;
  } else {
#if defined(_OPENMP)
    std::atomic<bool> failed{false};
    #pragma omp parallel num_threads(workers)
    {
      std::optional<StarLeanGridWorkspace> scratch;
      StarLeanRowScratch buffers;
      try {
        scratch.emplace(workspace);
      } catch (...) {
        failed.store(true, std::memory_order_relaxed);
      }
      #pragma omp for schedule(dynamic, 1)
      for (int index = 0; index < count; ++index) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
          evaluate(index, *scratch, buffers);
        } catch (...) {
          failed.store(true, std::memory_order_relaxed);
        }
      }
    }
    if (failed.load(std::memory_order_relaxed)) {
      throw std::runtime_error("Gaussian mixture row projection failed.");
    }
#else
    StarLeanRowScratch buffers;
    for (int index = 0; index < count; ++index) evaluate(index, workspace, buffers);
#endif
  }
  for (int index = 0; index < count; ++index) {
    if (row_density[index].empty()) continue;
    if (row_omitted[index] > 0) {
      input_omitted_mass = selnorm_mixture_compression_detail::round_up(
        input_omitted_mass + row_omitted[index]);
    }
    if (row_error[index] > 0) {
      absolute_error = selnorm_mixture_compression_detail::round_up(
        absolute_error + row_error[index]);
    }
    for (int point = 0; point < workspace.size; ++point) density[point] += row_density[index][point];
  }
}

// Room for every component a call stores per row: N per collecting context
// for a single group or an absorbed singleton, n * N otherwise, so the row
// buffers are allocated once.
void star_lean_reserve(const StarLeanSetup &setup, int contexts, const double *context_log_weights,
    StarLeanFragment &rows)
{
  std::size_t collecting = 0;
  for (int context = 0; context < contexts; ++context) {
    if (context_log_weights[context] != -std::numeric_limits<double>::infinity()) ++collecting;
  }
  if (collecting == 0) return;
  const std::size_t n = static_cast<std::size_t>(setup.order);
  for (const EnvelopeGroupGeometry &group : setup.geometry) {
    const std::size_t bound = collecting * (setup.groups == 1 || group.singleton_child ? n : n * n);
    for (const int row : group.row_index) {
      rows.means[row].reserve(bound);
      rows.coefficient[row].reserve(bound);
    }
  }
}

// Every context, threaded like the original context loop: each context is
// independent, fragments are concatenated per row in context order, and the
// first declining context (by index) decides the status, so the result and
// the decision do not depend on the thread count. A call whose collecting
// contexts all have a scale below star_lean_scale_floor declines here, from
// the context scales only.
int star_lean_rules(const StarLeanSetup &setup, const double *means, int contexts,
    const double *omega, const SelNormKernelData &selection, const double *nodes,
    const double *log_normalizers, const double *context_log_weights, int threads,
    std::vector<double> &context_local, StarLeanFragment &rows,
    long double *coefficient_error, const SelNormStarNodeCache::Entry *read,
    SelNormStarNodeCache::Entry *write)
{
  const int k = setup.k;
  rows.means.assign(k, {});
  rows.coefficient.assign(k, {});
  rows.underflow.assign(k, 0);
  rows.argument = 0;
  rows.scale_error = 0;
  rows.largest_scale = 0;
  rows.collecting = false;
  const auto collect = [&](int context) {
    return context_log_weights[context] != -std::numeric_limits<double>::infinity();
  };
  const int workers = threads > 1 && contexts > 1 ? std::min(threads, contexts) : 1;
  if (workers == 1) {
    star_lean_reserve(setup, contexts, context_log_weights, rows);
    StarLeanScratch scratch;
    for (int context = 0; context < contexts; ++context) {
      const int status = star_lean_context(setup, means, contexts, context, omega, selection,
        nodes, log_normalizers, context_log_weights[context], collect(context), scratch,
        &rows, &context_local[context], read, write);
      if (status != star_lean_used) return status;
    }
  } else {
    std::vector<StarLeanFragment> fragments(contexts);
    std::vector<int> status(contexts, star_lean_failed);
#if defined(_OPENMP)
    #pragma omp parallel num_threads(workers)
    {
      StarLeanScratch scratch;
      #pragma omp for schedule(dynamic, 1)
      for (int context = 0; context < contexts; ++context) {
        try {
          StarLeanFragment &fragment = fragments[context];
          fragment.means.assign(k, {});
          fragment.coefficient.assign(k, {});
          fragment.underflow.assign(k, 0);
          status[context] = star_lean_context(setup, means, contexts, context, omega, selection,
            nodes, log_normalizers, context_log_weights[context], collect(context), scratch,
            &fragment, &context_local[context], read, write);
        } catch (...) {
          status[context] = star_lean_failed;
        }
      }
    }
#else
    StarLeanScratch scratch;
    for (int context = 0; context < contexts; ++context) {
      StarLeanFragment &fragment = fragments[context];
      fragment.means.assign(k, {});
      fragment.coefficient.assign(k, {});
      fragment.underflow.assign(k, 0);
      status[context] = star_lean_context(setup, means, contexts, context, omega, selection,
        nodes, log_normalizers, context_log_weights[context], collect(context), scratch,
        &fragment, &context_local[context], read, write);
    }
#endif
    for (int context = 0; context < contexts; ++context) {
      if (status[context] != star_lean_used) return status[context];
    }
    for (int context = 0; context < contexts; ++context) {
      rows.argument = std::max(rows.argument, fragments[context].argument);
      rows.scale_error = std::max(rows.scale_error, fragments[context].scale_error);
      rows.largest_scale = std::max(rows.largest_scale, fragments[context].largest_scale);
      rows.collecting = rows.collecting || fragments[context].collecting;
    }
    // One aggregate row at a time, releasing the fragments it consumed.
    for (int row = 0; row < k; ++row) {
      std::size_t total = 0;
      for (const StarLeanFragment &fragment : fragments) total += fragment.means[row].size();
      rows.means[row].reserve(total);
      rows.coefficient[row].reserve(total);
      for (StarLeanFragment &fragment : fragments) {
        rows.means[row].insert(rows.means[row].end(), fragment.means[row].begin(), fragment.means[row].end());
        rows.coefficient[row].insert(rows.coefficient[row].end(),
          fragment.coefficient[row].begin(), fragment.coefficient[row].end());
        rows.underflow[row] += fragment.underflow[row];
        std::vector<double>().swap(fragment.means[row]);
        std::vector<double>().swap(fragment.coefficient[row]);
      }
    }
  }
  // Every collecting scale far below the working range: coefficients would
  // be zeroed in absolute units where the original path keeps small normal
  // values.
  if (rows.collecting && !(rows.largest_scale >= star_lean_scale_floor)) return star_lean_scale;
  *coefficient_error = star_lean_coefficient_error(setup, rows.argument, rows.scale_error);
  return std::isfinite(*coefficient_error) ? star_lean_used : star_lean_scale;
}

// The node cache's key: every input the raw node work depends on, value for
// value (the contexts' means, the covariance, selection scales, weights and
// partition, the inner rule, the primitive policy and the lane).
std::vector<double> star_lean_cache_key(const StarLeanSetup &setup, const std::vector<double> &covariance,
    const double *selection_se, const double *omega, const SelNormKernelData &selection, const double *means,
    int contexts, const double *nodes, const double *log_weights)
{
  const std::size_t k = static_cast<std::size_t>(setup.k), bins = static_cast<std::size_t>(selection.n_bins);
  const std::size_t order = static_cast<std::size_t>(setup.order);
  std::vector<double> key = {1.0, static_cast<double>(k), static_cast<double>(contexts),
    static_cast<double>(order), static_cast<double>(bins), static_cast<double>(selection.effect_sign),
    static_cast<double>(selection.telescope_probabilities), static_cast<double>(selection.bounded_cdf),
    static_cast<double>(setup.lane), static_cast<double>(setup.fused)};
  key.reserve(key.size() + contexts * k + covariance.size() + k + 3 * bins + 2 * order);
  key.insert(key.end(), means, means + static_cast<std::size_t>(contexts) * k);
  key.insert(key.end(), covariance.begin(), covariance.end());
  key.insert(key.end(), selection_se, selection_se + k);
  key.insert(key.end(), omega, omega + bins);
  key.insert(key.end(), selection.z_lower, selection.z_lower + bins);
  key.insert(key.end(), selection.z_upper, selection.z_upper + bins);
  key.insert(key.end(), nodes, nodes + order);
  key.insert(key.end(), log_weights, log_weights + order);
  return key;
}

// The bytes one cache entry keeps: its key (`key_size` doubles) and node work,
// the vector objects that hold them, and its record in the cache, counted
// twice for the spare capacity of the growing entry list. The largest size_t
// when the count does not fit, so such an entry is never admitted.
std::size_t star_lean_cache_bytes(const StarLeanSetup &setup, int contexts, std::size_t key_size)
{
  constexpr std::size_t none = std::numeric_limits<std::size_t>::max();
  const auto times = [](std::size_t a, std::size_t b) {
    return a == none || b == none || (b != 0 && a > none / b) ? none : a * b;
  };
  const auto plus = [](std::size_t a, std::size_t b) { return a > none - b ? none : a + b; };
  const std::size_t N = static_cast<std::size_t>(setup.order);
  std::size_t scaled = 0, product = 0;
  if (setup.groups == 1) {
    scaled = times(static_cast<std::size_t>(setup.k), N);
    product = N;
  } else {
    for (const EnvelopeGroupGeometry &group : setup.geometry) {
      if (group.singleton_child) {
        scaled = plus(scaled, N);
      } else {
        scaled = plus(scaled, times(group.row_index.size(), times(N, N)));
        product = plus(product, times(N, N));
      }
    }
  }
  // Integrals, common products and raw A in long double.
  const std::size_t extended = setup.groups == 1 ? 1 :
    plus(times(static_cast<std::size_t>(setup.groups) + 1, N), 1);
  // Per context: the node work and its four vectors (scaled, product, integral, common).
  const std::size_t context = plus(plus(times(plus(scaled, product), sizeof(double)),
    times(extended, sizeof(long double))), 2 * sizeof(std::vector<double>) + 2 * sizeof(std::vector<long double>));
  const std::size_t entry = 2 * sizeof(SelNormStarNodeCache::Entry);
  return plus(plus(times(static_cast<std::size_t>(contexts), context), times(key_size, sizeof(double))), entry);
}

// The staged outputs of the double-precision path.
struct StarLeanResult {
  std::vector<double> density, compact_log_normalizers;
  std::vector<int> route;
  double mass = 0, compression_error = 0, omitted_mass_error = 0;
  std::size_t components = 0;
  bool available = false;
};

// The whole double-precision path: eligibility, rules, row evaluation and
// the original path's final checks, with every output staged in *out. Any
// status other than star_lean_used leaves the caller's outputs to the
// original path; exceptions propagate to the caller's handler.
int star_lean_project(const std::vector<double> &covariance, int dimension,
    const double *selection_se, const SelNormCovarianceEnvelope &envelope,
    const double *omega, const SelNormKernelData &selection, const double *means,
    int contexts, const double *log_normalizers, const double *context_log_weights,
    const double *nodes, const double *log_weights, int order, const double *z, int size,
    double allowance, int threads, const double *cached_rules, const double *saved_rules,
    SelNormStarNodeCache *cache, StarLeanResult *out)
{
  StarLeanSetup setup;
  int status = star_lean_prepare(covariance, dimension, selection_se, envelope, omega, selection,
    means, contexts, log_weights, order, cached_rules, saved_rules, &setup);
  if (status != star_lean_used) return status;
  // The draw's node cache: a call with an entry of exactly its inputs reads
  // it; a mass-only call without one stores its node work while the budget
  // allows.
  const SelNormStarNodeCache::Entry *read = nullptr;
  SelNormStarNodeCache::Entry pending;
  SelNormStarNodeCache::Entry *write = nullptr;
  if (cache != nullptr) {
    std::vector<double> key = star_lean_cache_key(setup, covariance, selection_se, omega, selection, means,
      contexts, nodes, log_weights);
    for (const SelNormStarNodeCache::Entry &entry : cache->entries) {
      if (entry.key.size() == key.size() &&
          std::memcmp(entry.key.data(), key.data(), key.size() * sizeof(double)) == 0) {
        read = &entry;
        break;
      }
    }
    bool mass_only = true;
    for (int context = 0; context < contexts; ++context) {
      if (context_log_weights[context] != -std::numeric_limits<double>::infinity()) mass_only = false;
    }
    if (read != nullptr) {
      ++cache->hits;
    } else if (mass_only) {
      const std::size_t bytes = star_lean_cache_bytes(setup, contexts, key.size());
      if (bytes <= cache->budget && cache->bytes <= cache->budget - bytes) {
        pending.key = std::move(key);
        pending.bytes = bytes;
        pending.scaled.resize(contexts);
        pending.product.resize(contexts);
        pending.integral.resize(contexts);
        pending.common.resize(contexts);
        pending.raw.resize(contexts);
        write = &pending;
      } else {
        ++cache->refusals;
      }
    }
  }
  StarLeanResult result;
  result.compact_log_normalizers.assign(contexts, std::numeric_limits<double>::quiet_NaN());
  StarLeanFragment collected;
  long double coefficient_error = 0;
  status = star_lean_rules(setup, means, contexts, omega, selection, nodes, log_normalizers,
    context_log_weights, threads, result.compact_log_normalizers, collected, &coefficient_error, read,
    write);
  if (status != star_lean_used) return status;
  // The mass of the original path, from the same raw logarithms.
  double log_mass = -std::numeric_limits<double>::infinity();
  std::size_t active_contexts = 0;
  for (int context = 0; context < contexts; ++context) {
    const double local = result.compact_log_normalizers[context];
    const bool collect = context_log_weights[context] != -std::numeric_limits<double>::infinity();
    active_contexts += collect;
    if (log_normalizers == nullptr && collect) {
      log_mass = log_add_exp(log_mass, context_log_weights[context]);
    } else if (log_normalizers != nullptr) {
      log_mass = log_add_exp(log_mass, context_log_weights[context] -
        log_normalizers[context] + local);
    }
  }
  result.route.assign(dimension, star_lean_row_empty);
  result.density.assign(size, 0.0);
  if (active_contexts == 0) {
    // The original path's zero-mass, unavailable result.
    if (write != nullptr) {
      // Charge the entry once it is stored: a failed insertion charges nothing.
      const std::size_t bytes = pending.bytes;
      cache->entries.push_back(std::move(pending));
      cache->bytes += bytes;
      ++cache->stores;
    }
    *out = std::move(result);
    return star_lean_used;
  }
  // The grid weights of the original path.
  std::vector<double> grid_weight(size);
  for (int point = 0; point < size; ++point) {
    int bin = 0;
    for (int candidate = 0; candidate < selection.n_bins; ++candidate) {
      const double value = selection.effect_sign * z[point];
      if (value >= selection.z_lower[candidate] && value <= selection.z_upper[candidate]) {
        bin = candidate;
        break;
      }
    }
    grid_weight[point] = omega[bin];
  }
  StarLeanGridWorkspace mixture(z, size, grid_weight.data());
  std::vector<StarLeanRow> rows(dimension);
  for (const EnvelopeGroupGeometry &group : setup.geometry) {
    for (std::size_t member = 0; member < group.row_index.size(); ++member) {
      rows[group.row_index[member]].sd = group.residual_sd[member];
    }
  }
  for (int row = 0; row < dimension; ++row) {
    rows[row].mean = collected.means[row].data();
    rows[row].coefficient = collected.coefficient[row].data();
    rows[row].count = collected.means[row].size();
    rows[row].underflow = collected.underflow[row];
    rows[row].sei = selection_se[row];
    result.components += rows[row].count;
  }
  // Unit roundoffs of one evaluated point beyond the planner's Horner and
  // moment charges: the ordinate (16), its product, the grid weight applied
  // in long double, and the long-double scale and its product (6, covering
  // double-width long double); an exact term adds the coefficient's scaling
  // and one for an ordinate past the Cephes range.
  const long double unit = std::numeric_limits<double>::epsilon() / 2.0L;
  StarLeanGrid grid;
  grid.sorted = std::is_sorted(z, z + size);
  grid.coefficient_error = coefficient_error;
  grid.lane = setup.lane;
  grid.polynomial_point = selnorm_mixture_compression_detail::gamma(24, unit);
  grid.exact_point = selnorm_mixture_compression_detail::gamma(26, unit);
  std::vector<long double> values;
  long double error = 0.0L, input_omitted_mass = 0.0L;
  star_lean_evaluate_rows(rows, allowance, grid, mixture, values, error, input_omitted_mass,
    result.route, threads);
  // The original path's final checks; a failure leaves the call to that path.
  for (int point = 0; point < size; ++point) {
    result.density[point] = static_cast<double>(values[point]);
    if (!std::isfinite(result.density[point]) || result.density[point] < 0.0) return star_lean_failed;
  }
  if (input_omitted_mass > 0) {
    const long double weighted = input_omitted_mass * *std::max_element(omega, omega + selection.n_bins);
    if (!(weighted > 0) || !std::isfinite(weighted)) return star_lean_failed;
    input_omitted_mass = selnorm_mixture_compression_detail::round_up(weighted);
  }
  double represented_omission = static_cast<double>(input_omitted_mass);
  if (static_cast<long double>(represented_omission) < input_omitted_mass)
    represented_omission = std::nextafter(represented_omission, std::numeric_limits<double>::infinity());
  if (!std::isfinite(represented_omission)) return star_lean_failed;
  result.omitted_mass_error = represented_omission;
  result.mass = std::exp(log_mass);
  result.compression_error = static_cast<double>(error);
  if (static_cast<long double>(result.compression_error) < error) {
    result.compression_error = std::nextafter(result.compression_error, std::numeric_limits<double>::infinity());
  }
  if (!(std::isfinite(result.mass) && result.mass > 0.0 && std::isfinite(result.compression_error))) {
    return star_lean_failed;
  }
  result.available = true;
  *out = std::move(result);
  return star_lean_used;
}
