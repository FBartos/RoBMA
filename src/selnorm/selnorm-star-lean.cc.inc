// Double-precision path of the deterministic context star projection
// (cpp_selnorm_context_star_projection, behind the zplot controllers).
// Included by selnorm-mv.cc inside its anonymous namespace, after the envelope
// geometry, the Gaussian mixture evaluator and the mixture planner.
//
// The path computes the same finite rule as the original log-scale path: the
// same step normalizers P (cpp_selnorm_step_normalizer_values routes each
// batch exactly as cpp_selnorm_step_normalizer_product routes the same batch
// of the log-scale path), the same nodes and weights, component means formed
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
  std::vector<SelNormNormalizerValue> slots;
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
  return star_lean_used;
}

// Scaled step normalizers P * 2^-exponent at `count` locations, from one call
// of the value routine: one batch of the log-scale path.
bool star_lean_normalizers(const StarLeanSetup &setup, const double *location,
    std::size_t count, double sd, double sei, const double *omega,
    const SelNormKernelData &selection, StarLeanScratch &scratch, double *out)
{
  if (scratch.slots.size() < count) scratch.slots.resize(count);
  if (!cpp_selnorm_step_normalizer_values(location, count, sd, sei, omega, selection,
      scratch.slots.data())) return false;
  if (setup.exponent == 0) {
    for (std::size_t i = 0; i < count; ++i) out[i] = scratch.slots[i].value;
  } else {
    for (std::size_t i = 0; i < count; ++i) out[i] = scratch.slots[i].value * setup.inverse_scale;
  }
  return true;
}


// product[i] *= factor[i], and the coefficients target[i] = scale[i] *
// (product[i] / factor[i]) with those below star_lean_underflow set to zero
// (counted). Plain IEEE products and quotients: every lane gives the scalar
// value.
#if SELNORM_TAIL_HAS_AVX2
#pragma GCC push_options
#pragma GCC target("avx512f,avx512dq,avx512vl,avx2,fma")
void star_lean_multiply_avx512(double *product, const double *factor, std::size_t count)
{
  std::size_t i = 0;
  for (; i + 8 <= count; i += 8) {
    _mm512_storeu_pd(product + i, _mm512_mul_pd(_mm512_loadu_pd(product + i), _mm512_loadu_pd(factor + i)));
  }
  if (i < count) {
    const __mmask8 active = static_cast<__mmask8>((1u << (count - i)) - 1u);
    _mm512_mask_storeu_pd(product + i, active, _mm512_mul_pd(_mm512_maskz_loadu_pd(active, product + i),
      _mm512_maskz_loadu_pd(active, factor + i)));
  }
}
std::size_t star_lean_emit_avx512(const double *scale, const double *product, const double *factor,
    std::size_t count, double *target)
{
  std::size_t small = 0, i = 0;
  const __m512d limit = _mm512_set1_pd(star_lean_underflow);
  for (; i < count; i += 8) {
    const __mmask8 active = count - i >= 8 ? static_cast<__mmask8>(0xFF) :
      static_cast<__mmask8>((1u << (count - i)) - 1u);
    const __m512d one = _mm512_set1_pd(1.0);
    const __m512d quotient = _mm512_div_pd(_mm512_mask_loadu_pd(one, active, product + i),
      _mm512_mask_loadu_pd(one, active, factor + i));
    const __m512d value = _mm512_mul_pd(_mm512_mask_loadu_pd(one, active, scale + i), quotient);
    const __mmask8 kept = _mm512_cmp_pd_mask(value, limit, _CMP_GE_OQ) & active;
    small += __builtin_popcount(static_cast<unsigned>(active & static_cast<__mmask8>(~kept)));
    _mm512_mask_storeu_pd(target + i, active, _mm512_maskz_mov_pd(kept, value));
  }
  return small;
}
#pragma GCC pop_options
#endif

void star_lean_multiply(double *product, const double *factor, std::size_t count)
{
#if SELNORM_TAIL_HAS_AVX2
  if (selnorm_tail::star_avx512_available()) {
    star_lean_multiply_avx512(product, factor, count);
    return;
  }
#endif
  for (std::size_t i = 0; i < count; ++i) product[i] *= factor[i];
}

std::size_t star_lean_emit(const double *scale, const double *product, const double *factor,
    std::size_t count, double *target)
{
#if SELNORM_TAIL_HAS_AVX2
  if (selnorm_tail::star_avx512_available()) return star_lean_emit_avx512(scale, product, factor, count, target);
#endif
  std::size_t small = 0;
  for (std::size_t i = 0; i < count; ++i) {
    const double value = scale[i] * (product[i] / factor[i]);
    const bool kept = value >= star_lean_underflow;
    small += !kept;
    target[i] = kept ? value : 0.0;
  }
  return small;
}


// location[i] = base + loading * (nodes[i] + 0.0), the conditional node means of
// the log-scale path, in its expression form (cluster_rule_log_integral in
// selnorm-mv.cc, this translation unit). The scalar lane writes that expression
// without a rounding barrier, so a build that contracts it into a fused
// multiply-add (-ffp-contract=fast with FMA in the target, as on x86-64-v3 or
// aarch64) fuses it exactly as it fuses the original path. The AVX-512 lane
// follows the scalar lane of this build: star_lean_location_fused() evaluates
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

#if SELNORM_TAIL_HAS_AVX2
#pragma GCC push_options
#pragma GCC target("avx512f,avx512dq,avx512vl,avx2,fma")
void star_lean_affine_avx512(double base, double loading, const double *nodes, std::size_t count,
    double *location)
{
  static const bool fused = star_lean_location_fused();
  const __m512d b = _mm512_set1_pd(base), l = _mm512_set1_pd(loading), zero = _mm512_setzero_pd();
  for (std::size_t i = 0; i < count; i += 8) {
    const __mmask8 active = count - i >= 8 ? static_cast<__mmask8>(0xFF) :
      static_cast<__mmask8>((1u << (count - i)) - 1u);
    const __m512d node = _mm512_add_pd(_mm512_maskz_loadu_pd(active, nodes + i), zero);
    __m512d value;
    if (fused) {
      value = _mm512_fmadd_pd(l, node, b);
    } else {
      // The barrier keeps this region's own contraction from fusing them.
      __m512d product = _mm512_mul_pd(l, node);
      __asm__("" : "+v"(product));
      value = _mm512_add_pd(b, product);
    }
    _mm512_mask_storeu_pd(location + i, active, value);
  }
}
#pragma GCC pop_options
#endif

void star_lean_affine(double base, double loading, const double *nodes, std::size_t count,
    double *location)
{
#if SELNORM_TAIL_HAS_AVX2
  if (selnorm_tail::star_avx512_available()) {
    star_lean_affine_avx512(base, loading, nodes, count, location);
    return;
  }
#endif
  for (std::size_t i = 0; i < count; ++i) location[i] = base + loading * (nodes[i] + 0.0);
}

// One context: raw A (always) and, when `collect`, the components of every
// row in the original order of the log-scale path.
int star_lean_context(const StarLeanSetup &setup, const double *means, int contexts,
    int context, const double *omega, const SelNormKernelData &selection,
    const double *nodes, const double *log_normalizers, double context_log_weight,
    bool collect, StarLeanScratch &scratch, StarLeanFragment *out, double *local)
{
  const int k = setup.k, n = setup.order, G = setup.groups;
  const std::size_t N = static_cast<std::size_t>(n);
  const auto mean_of = [&](int row) { return means[context + static_cast<std::size_t>(contexts) * row]; };
  const auto underflow = [](double value) { return !(value >= star_lean_underflow); };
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
    scratch.product.assign(N, 1.0);
    for (int member = 0; member < size; ++member) {
      const int row = group.row_index[member];
      const double m = mean_of(row), loading = group.loading[member];
      double *location = scratch.location.data();
      star_lean_affine(m, loading, nodes, N, location);
      double *scaled = scratch.scaled.data() + static_cast<std::size_t>(member) * N;
      if (!star_lean_normalizers(setup, location, N, group.residual_sd[member],
          group.selection_se[member], omega, selection, scratch, scaled)) return star_lean_normalizer;
      star_lean_multiply(scratch.product.data(), scaled, N);
      if (collect) out->means[row].insert(out->means[row].end(), location, location + N);
    }
    long double A = 0;
    for (int q = 0; q < n; ++q) A += setup.weight_long[q] * static_cast<long double>(scratch.product[q]);
    if (!(A > 0) || !std::isfinite(A)) return star_lean_normalizer;
    const long double log_tilde = std::log(A);
    *local = static_cast<double>(k * setup.log_scale + log_tilde);
    if (!collect) return star_lean_used;
    double sigma = 0;
    if (!scale(log_tilde + k * setup.log_scale, A_error, &sigma)) return star_lean_scale;
    scratch.gamma.resize(N);
    for (int q = 0; q < n; ++q) scratch.gamma[q] = sigma * setup.weight[q];
    for (int member = 0; member < size; ++member) {
      const int row = group.row_index[member];
      const double *scaled = scratch.scaled.data() + static_cast<std::size_t>(member) * N;
      std::vector<double> &target = out->coefficient[row];
      const std::size_t start = target.size();
      target.resize(start + N);
      out->underflow[row] += star_lean_emit(scratch.gamma.data(), scratch.product.data(), scaled, N,
        target.data() + start);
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
  scratch.product.resize(product_size);
  for (int g = 0; g < G; ++g) {
    const EnvelopeGroupGeometry &group = setup.geometry[g];
    if (!group.singleton_child) continue;
    const int row = group.row_index[0];
    double *location = scratch.location.data();
    const double m = mean_of(row);
    for (int p = 0; p < n; ++p) location[p] = m + group.common_loading[0] * nodes[p];
    double *scaled = scratch.scaled.data() + scaled_offset[row];
    if (!star_lean_normalizers(setup, location, N, group.residual_sd[0], group.selection_se[0],
        omega, selection, scratch, scaled)) return star_lean_normalizer;
    for (int p = 0; p < n; ++p) scratch.integral_long[g * N + p] = scaled[p];
    if (collect) out->means[row].insert(out->means[row].end(), location, location + N);
  }
  for (int g = 0; g < G; ++g) {
    const EnvelopeGroupGeometry &group = setup.geometry[g];
    if (group.singleton_child) continue;
    const int size = static_cast<int>(group.row_index.size());
    if (collect) {
      for (int member = 0; member < size; ++member) {
        std::vector<double> &target = out->means[group.row_index[member]];
        target.reserve(target.size() + N * N);
      }
    }
    double *product = scratch.product.data() + product_offset[g];
    std::fill_n(product, N * N, 1.0);
    scratch.location.resize(N * N);
    for (int member = 0; member < size; ++member) {
      const int row = group.row_index[member];
      double *location = scratch.location.data();
      double *scaled = scratch.scaled.data() + scaled_offset[row];
      for (int p = 0; p < n; ++p) {
        // The log-scale path forms the conditional mean first, then the child
        // shift, and routes the step normalizers of each common node as one
        // batch (a failing batch check moves only that batch to the per-node
        // form), so each common node is one call here too.
        const double base = mean_of(row) + group.common_loading[member] * nodes[p];
        double *block = location + static_cast<std::size_t>(p) * N;
        star_lean_affine(base, group.loading[member], nodes, N, block);
        if (!star_lean_normalizers(setup, block, N, group.residual_sd[member],
            group.selection_se[member], omega, selection, scratch,
            scaled + static_cast<std::size_t>(p) * N)) return star_lean_normalizer;
      }
      // The products over the group's rows, in row order, at every (p, q).
      star_lean_multiply(product, scaled, N * N);
      if (collect) out->means[row].insert(out->means[row].end(), location, location + N * N);
    }
    for (int p = 0; p < n; ++p) {
      const double *row_product = product + static_cast<std::size_t>(p) * N;
      long double integral = 0;
      for (int q = 0; q < n; ++q) integral += setup.weight_long[q] * static_cast<long double>(row_product[q]);
      scratch.integral_long[g * N + p] = integral;
    }
  }
  scratch.common_long.assign(N, 1.0L);
  long double A = 0;
  for (int p = 0; p < n; ++p) {
    for (int g = 0; g < G; ++g) scratch.common_long[p] *= scratch.integral_long[g * N + p];
    A += setup.weight_long[p] * scratch.common_long[p];
  }
  if (!(A > 0) || !std::isfinite(A)) return star_lean_normalizer;
  const long double log_tilde = std::log(A);
  *local = static_cast<double>(k * setup.log_scale + log_tilde);
  if (!collect) return star_lean_used;
  double sigma = 0;
  if (!scale(log_tilde + k * setup.log_scale, A_error, &sigma)) return star_lean_scale;
  scratch.gamma.resize(N);
  std::vector<std::size_t> start(k, 0);
  for (int g = 0; g < G; ++g) {
    const EnvelopeGroupGeometry &group = setup.geometry[g];
    const int size = static_cast<int>(group.row_index.size());
    for (int member = 0; member < size; ++member) {
      std::vector<double> &target = out->coefficient[group.row_index[member]];
      start[group.row_index[member]] = target.size();
      target.resize(target.size() + (group.singleton_child ? N : N * N));
    }
    for (int p = 0; p < n; ++p) {
      const double others = static_cast<double>(scratch.common_long[p] / scratch.integral_long[g * N + p]);
      const double beta = (sigma * setup.weight[p]) * others;
      if (group.singleton_child) {
        const int row = group.row_index[0];
        double value = beta;
        if (underflow(value)) { value = 0; ++out->underflow[row]; }
        out->coefficient[row][start[row] + p] = value;
        continue;
      }
      for (int q = 0; q < n; ++q) scratch.gamma[q] = beta * setup.weight[q];
      const double *product = scratch.product.data() + product_offset[g] + static_cast<std::size_t>(p) * N;
      for (int member = 0; member < size; ++member) {
        const int row = group.row_index[member];
        const double *scaled = scratch.scaled.data() + scaled_offset[row] + static_cast<std::size_t>(p) * N;
        double *target = out->coefficient[row].data() + start[row] + static_cast<std::size_t>(p) * N;
        out->underflow[row] += star_lean_emit(scratch.gamma.data(), product, scaled, N, target);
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
  long double coefficient_error = 0, polynomial_point = 0, exact_point = 0;
};

struct StarLeanRowScratch {
  std::vector<double> t, ordinate, logs, accum;
  std::vector<int> pending;
  SelNormLinearPlanScratch planner;
  SelNormMixtureCompression plan;
};


// A moment group's polynomial points over [first, last) of a nondecreasing
// grid: t = fma(z, sei, -center) / sd, the guarded double Horner of
// selnorm_gaussian_moment_point, exp(-t^2/2) within the Cephes range and
// accum[i] += p(t) exp(-t^2/2) at every point with a positive grid weight
// where every guard holds and the value is positive. The grid weight itself
// is applied once per point by the caller. Every other weighted point is
// listed in `pending` for the scalar evaluation (long-double Horner or the
// original components); the count is returned.
#if SELNORM_TAIL_HAS_AVX2
#pragma GCC push_options
#pragma GCC target("avx512f,avx512dq,avx512vl,avx2,fma")
#define STAR_LEAN_SEPARATE(value) __asm__("" : "+v"(value))
int star_lean_group_avx512(const double *z, const double *weight, int first, int last,
    double sei, double center, double sd, const double *coefficient, double *accum, int *pending)
{
  const __m512d infinity = _mm512_set1_pd(std::numeric_limits<double>::infinity());
  const __m512d smallest = _mm512_set1_pd(std::numeric_limits<double>::min());
  const __m512d zero = _mm512_setzero_pd();
  const auto normal_or_zero = [&](__m512d x) {
    const __m512d magnitude = _mm512_abs_pd(x);
    return _mm512_cmp_pd_mask(magnitude, infinity, _CMP_LT_OQ) &
      (_mm512_cmp_pd_mask(magnitude, smallest, _CMP_GE_OQ) | _mm512_cmp_pd_mask(x, zero, _CMP_EQ_OQ));
  };
  int count = 0;
  for (int start = first; start < last; start += 8) {
    const int lanes = std::min(8, last - start);
    const __mmask8 active = static_cast<__mmask8>((1u << lanes) - 1u);
    const __m512d location = _mm512_mask_loadu_pd(_mm512_set1_pd(z[start]), active, z + start);
    const __m512d w = _mm512_mask_loadu_pd(zero, active, weight + start);
    const __m512d t = _mm512_div_pd(_mm512_fmadd_pd(location, _mm512_set1_pd(sei),
      _mm512_set1_pd(-center)), _mm512_set1_pd(sd));
    __mmask8 safe = normal_or_zero(t) &
      _mm512_cmp_pd_mask(_mm512_abs_pd(t), _mm512_set1_pd(selnorm_tail::tail_cut), _CMP_LE_OQ);
    __m512d result = _mm512_set1_pd(coefficient[7]);
    for (int k = 6; k >= 0; --k) {
      __m512d product = _mm512_mul_pd(result, t);
      STAR_LEAN_SEPARATE(product);
      const __mmask8 product_zero = _mm512_cmp_pd_mask(product, zero, _CMP_EQ_OQ);
      safe &= normal_or_zero(product) & (static_cast<__mmask8>(~product_zero) |
        _mm512_cmp_pd_mask(result, zero, _CMP_EQ_OQ) | _mm512_cmp_pd_mask(t, zero, _CMP_EQ_OQ));
      const __m512d term = _mm512_set1_pd(coefficient[k]);
      result = _mm512_add_pd(product, term);
      const __mmask8 result_zero = _mm512_cmp_pd_mask(result, zero, _CMP_EQ_OQ);
      safe &= normal_or_zero(result) & (static_cast<__mmask8>(~result_zero) |
        (product_zero & (coefficient[k] == 0 ? 0xFF : 0)));
    }
    const __m512d ordinate = selnorm_tail::wide_kernel::gaussian_ordinate(t);
    __m512d value = _mm512_mul_pd(result, ordinate);
    STAR_LEAN_SEPARATE(value);
    safe &= _mm512_cmp_pd_mask(result, zero, _CMP_GT_OQ) &
      _mm512_cmp_pd_mask(value, zero, _CMP_GT_OQ) & _mm512_cmp_pd_mask(value, infinity, _CMP_LT_OQ);
    const __mmask8 weighted = active & _mm512_cmp_pd_mask(w, zero, _CMP_GT_OQ);
    safe &= weighted;
    _mm512_mask_storeu_pd(accum + start, safe,
      _mm512_add_pd(_mm512_mask_loadu_pd(zero, safe, accum + start), value));
    unsigned left = static_cast<unsigned>(weighted & static_cast<__mmask8>(~safe));
    while (left != 0) {
      const int lane = __builtin_ctz(left);
      pending[count++] = start + lane;
      left &= left - 1;
    }
  }
  return count;
}
#undef STAR_LEAN_SEPARATE
#pragma GCC pop_options
#endif

// The same in portable scalar arithmetic (no AVX-512 state).
int star_lean_group_scalar(const double *z, const double *weight, int first, int last,
    double sei, double center, double sd, const double *coefficient, double *accum,
    int *pending, double *t, double *ordinate)
{
  int count = 0;
  selnorm_tail::gaussian_ordinates_affine(z + first, last - first, sei, center, sd, t, ordinate);
  for (int point = first; point < last; ++point) {
    if (!(weight[point] > 0.0)) continue;
    const double x = t[point - first];
    bool safe = std::isfinite(x) && (x == 0 || std::isnormal(x)) &&
      std::fabs(x) <= selnorm_tail::tail_cut;
    double result = coefficient[7];
    for (int k = 6; k >= 0 && safe; --k) {
      const double previous = result;
      const double product = selnorm_tail::separate_rounding(previous * x);
      safe = std::isfinite(product) && (product == 0 ? previous == 0 || x == 0 : std::isnormal(product));
      if (!safe) break;
      result = product + coefficient[k];
      safe = std::isfinite(result) && (result == 0 ?
        product == 0 && coefficient[k] == 0 : std::isnormal(result));
    }
    if (safe && result > 0) {
      const double value = selnorm_tail::separate_rounding(result * ordinate[point - first]);
      if (value > 0 && std::isfinite(value)) {
        accum[point] += value;
        continue;
      }
    }
    pending[count++] = point;
  }
  return count;
}

// One row: the linear plan and its double evaluation, or (planner refusal,
// zero allowance, a grid below 16 points) the original evaluator of the row
// from the logarithms of its coefficients. Either way the whole row uses one
// evaluator, returned as its route; the caller reduces rows in their original
// order.
int star_lean_row(const StarLeanRow &row, double compression_allowance,
    long double row_allowance, const StarLeanGrid &grid,
    SelNormMixtureProjectionWorkspace &workspace, StarLeanRowScratch &scratch,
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
      grid.polynomial_point, grid.exact_point, &plan, &scale, scratch.planner);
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
    selnorm_evaluate_gaussian_mixture_row(original, compression_allowance, row_allowance,
      workspace, error, omitted_mass);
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
    selnorm_tail::gaussian_ordinates_affine(z + point, 1, row.sei, center, row.sd, &t, &ordinate);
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
  // A point the double Horner declined: the long-double Horner of
  // selnorm_gaussian_moment_point, else the original components.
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
#if SELNORM_TAIL_HAS_AVX2
  const bool wide = selnorm_tail::star_avx512_available();
#else
  const bool wide = false;
#endif
  for (SelNormGaussianMomentGroup const &group : plan.groups) {
    if (group.source_count == 1) {
      // Singletons use their original coefficient at every weighted point.
      const std::size_t original = plan.source_index[group.source_begin];
      const double coefficient = row.coefficient[original] * inverse_scale;
      selnorm_tail::gaussian_ordinates_affine(z, size, row.sei, row.mean[original], row.sd,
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
#if SELNORM_TAIL_HAS_AVX2
      const int count = wide ?
        star_lean_group_avx512(z, weight, first, last, row.sei, group.mean, row.sd,
          group.coefficient.data(), accum, pending) :
        star_lean_group_scalar(z, weight, first, last, row.sei, group.mean, row.sd,
          group.coefficient.data(), accum, pending, scratch.t.data(), scratch.ordinate.data());
#else
      const int count = star_lean_group_scalar(z, weight, first, last, row.sei, group.mean, row.sd,
        group.coefficient.data(), accum, pending, scratch.t.data(), scratch.ordinate.data());
#endif
      for (int index = 0; index < count; ++index) declined(group, pending[index]);
      continue;
    }
    for (int point = first; point < last; ++point) {
      if (!(weight[point] > 0.0)) continue;
      if (!grid.sorted && beyond(group, score(point, group.mean))) continue;
      if (group.constant) {
        double t = 0, ordinate = 0;
        selnorm_tail::gaussian_ordinates_affine(z + point, 1, row.sei, group.mean, row.sd, &t, &ordinate);
        const bool ordinary = group.double_safe && std::isfinite(t) && (t == 0 || std::isnormal(t));
        if (ordinary) accum[point] += group.coefficient[0] * ordinate;
        else density[point] += group.coefficient_long[0] * ordinate;
        continue;
      }
      if (group.double_safe) {
        int pending = 0;
        double t = 0, ordinate = 0;
        if (star_lean_group_scalar(z, weight, point, point + 1, row.sei, group.mean, row.sd,
            group.coefficient.data(), accum, &pending, &t, &ordinate) == 0) continue;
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
    StarLeanGrid const &grid, SelNormMixtureProjectionWorkspace &workspace,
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
  const auto evaluate = [&](int index, SelNormMixtureProjectionWorkspace &scratch,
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
      std::optional<SelNormMixtureProjectionWorkspace> scratch;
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
    long double *coefficient_error)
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
    StarLeanScratch scratch;
    for (int context = 0; context < contexts; ++context) {
      const int status = star_lean_context(setup, means, contexts, context, omega, selection,
        nodes, log_normalizers, context_log_weights[context], collect(context), scratch,
        &rows, &context_local[context]);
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
            &fragment, &context_local[context]);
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
        &fragment, &context_local[context]);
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
    StarLeanResult *out)
{
  StarLeanSetup setup;
  int status = star_lean_prepare(covariance, dimension, selection_se, envelope, omega, selection,
    means, contexts, log_weights, order, cached_rules, saved_rules, &setup);
  if (status != star_lean_used) return status;
  StarLeanResult result;
  result.compact_log_normalizers.assign(contexts, std::numeric_limits<double>::quiet_NaN());
  StarLeanFragment collected;
  long double coefficient_error = 0;
  status = star_lean_rules(setup, means, contexts, omega, selection, nodes, log_normalizers,
    context_log_weights, threads, result.compact_log_normalizers, collected, &coefficient_error);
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
  SelNormMixtureProjectionWorkspace mixture(z, size, grid_weight.data());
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
