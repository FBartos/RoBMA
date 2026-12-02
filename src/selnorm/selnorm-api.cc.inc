#include "selnorm-cdf-table-data.h"

double cpp_selnorm_bounded_cdf_absolute_error()
{
  return selnorm_cdf_table::absolute_error;
}

double cpp_selnorm_normal_lpdf(double x, double mean, double sd)
{
  if (!(sd > 0) || !std::isfinite(sd) || !std::isfinite(mean) ||
      std::isnan(x)) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  const double score = stable_normal_score(x, mean, sd);
  return dnorm(score, 0, 1, true) - std::log(sd);
}

double cpp_selnorm_affine_normal_lpdf_log_scale(
  double z, double sei, double mean, double sd, double log_scale)
{
  if (!(sei > 0) || !std::isfinite(sei) ||
      !(sd > 0) || !std::isfinite(sd) || !std::isfinite(mean) ||
      std::isnan(z)) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  const double score = stable_affine_score(z, sei, mean, sd);
  return dnorm(score, 0, 1, true) + log_scale;
}

double cpp_selnorm_affine_normal_pdf_log_scale(
  double z, double sei, double mean, double sd, double log_scale)
{
  if (!(sei > 0) || !std::isfinite(sei) ||
      !(sd > 0) || !std::isfinite(sd) || !std::isfinite(mean) ||
      std::isnan(z)) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  const double score = stable_affine_score(z, sei, mean, sd);
  const double density = Rf_dnorm4(score, 0, 1, false);
  const double scale = sei / sd;
  if (std::isnormal(density) && std::isnormal(scale)) {
    return density * scale;
  }
  // Retain the log-scale evaluation when either factor would lose tail mass
  // to underflow, or the Jacobian would overflow before multiplication.
  return std::exp(dnorm(score, 0, 1, true) + log_scale);
}

double cpp_selnorm_normal_interval_log_prob(
  double lower, double upper, double mean, double sd)
{
  const double width = upper - lower;
  if (width > 0 && std::isfinite(width) && width / sd <= 1e-5) {
    double log_p;
    if (narrow_normal_log_probability(width, sd, stable_normal_score(lower, mean, sd),
                                       stable_normal_score(upper, mean, sd), log_p)) return log_p;
  }
  return interval_log_prob(lower, upper, mean, sd);
}

double cpp_selnorm_normal_interval_quantile(
  double lower, double upper, double mean, double sd, double u)
{
  return truncated_normal_quantile(lower, upper, mean, sd, u);
}

double cpp_selnorm_kernel_lpdf(
  double y,
  double mu_num,
  double sigma_num,
  double mu_norm,
  double sigma_norm,
  double sei,
  double weight,
  const double *omega,
  int obs_bin,
  double alpha,
  int phack_kind,
  int kernel_mode,
  const SelNormKernelData &data,
  int omega_stride,
  bool validate_omega)
{
  if (!(sigma_num > 0) || !std::isfinite(sigma_num) ||
      !(sigma_norm > 0) || !std::isfinite(sigma_norm) ||
      !(sei > 0) || !std::isfinite(sei) ||
      !std::isfinite(mu_num) || !std::isfinite(mu_norm) ||
      !(weight > 0) || !std::isfinite(weight)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (!valid_kernel_mode(kernel_mode) ||
      !(data.effect_sign == 1 || data.effect_sign == -1) ||
      !valid_phack_kind(phack_kind) ||
      !valid_phack_kind(data.q)) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  const int mode = kernel_mode;
  const int q = phack_kind > 0 ? phack_kind : data.q;
  const bool use_step = mode == SELKERNEL_STEP ||
    mode == SELKERNEL_STEP_PHACK_POWER;
  const bool use_phack = (mode == SELKERNEL_PHACK_POWER ||
    mode == SELKERNEL_STEP_PHACK_POWER) && phack_kind > 0 && alpha > 0;

  const double signed_y       = data.effect_sign * y;
  const double signed_mu_num  = data.effect_sign * mu_num;
  double log_lik = cpp_selnorm_normal_lpdf(
    signed_y, signed_mu_num, sigma_num
  );

  if (mode == SELKERNEL_NORMAL) {
    return weight * log_lik;
  }

  if (use_phack && (!(alpha >= 0) || !(alpha < 1) || !valid_phack_kind(q))) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  const double signed_mu_norm = data.effect_sign * mu_norm;
  double mean_z = 0;
  double sd_z   = 1;
  double log_beta = -INFINITY;
  if (use_phack) {
    mean_z  = signed_mu_norm / sei;
    sd_z    = sigma_norm / sei;
    log_beta = phack_log_beta(alpha, q, data, mean_z, sd_z);
    const double z = signed_y / sei;
    const double log_r = phack_log_kernel_weight(
      z, alpha, log_beta, q, data
    );
    if (log_r == -INFINITY) {
      return -INFINITY;
    }
    if (!std::isfinite(log_r)) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    log_lik += log_r;
  }

  if (use_step) {
    if (obs_bin < 1 || obs_bin > data.n_bins) {
      return std::numeric_limits<double>::quiet_NaN();
    }

    if (validate_omega) {
      if (!validate_omega_values(omega, data, omega_stride)) {
        return std::numeric_limits<double>::quiet_NaN();
      }
    }

    const double observed_weight = omega_at(omega, obs_bin, omega_stride);
    if (!(observed_weight > 0)) {
      return -INFINITY;
    }
    if (observed_weight != 1) {
      log_lik += std::log(observed_weight);
    }
  }

  double log_normalizer = 0;
  if (mode == SELKERNEL_STEP ||
      (mode == SELKERNEL_STEP_PHACK_POWER && !use_phack)) {
    log_normalizer = cpp_selnorm_step_log_norm(
      mu_norm, sigma_norm, sei, omega, data, omega_stride, false
    );
  } else if (mode == SELKERNEL_STEP_PHACK_POWER) {
    log_normalizer = combined_log_normalizer(
      omega, use_phack ? alpha : 0, log_beta, use_phack ? q : 0,
      data, mean_z, sd_z, omega_stride
    );
  }

  if (!std::isfinite(log_normalizer)) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  log_lik -= log_normalizer;
  return weight == 1 ? log_lik : weight * log_lik;
}

double cpp_selnorm_kernel_log_norm(
  double mean,
  double sd,
  double sei,
  const double *omega,
  double alpha,
  int phack_kind,
  int kernel_mode,
  const SelNormKernelData &data,
  int omega_stride,
  bool validate_omega)
{
  if (!(sd > 0) || !std::isfinite(sd) ||
      !(sei > 0) || !std::isfinite(sei) || !std::isfinite(mean) ||
      !valid_kernel_mode(kernel_mode) ||
      !(data.effect_sign == 1 || data.effect_sign == -1) ||
      !valid_phack_kind(phack_kind) ||
      !valid_phack_kind(data.q)) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  if (kernel_mode == SELKERNEL_NORMAL ||
      kernel_mode == SELKERNEL_PHACK_POWER) {
    return 0;
  }

  if (validate_omega && !validate_omega_values(omega, data, omega_stride)) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  const int q = phack_kind > 0 ? phack_kind : data.q;
  const bool use_phack = kernel_mode == SELKERNEL_STEP_PHACK_POWER &&
    phack_kind > 0 && alpha > 0;

  if (use_phack && (!(alpha >= 0) || !(alpha < 1) || !valid_phack_kind(q))) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  double mean_z = 0;
  double sd_z   = 1;
  if (use_phack) {
    mean_z = data.effect_sign * mean / sei;
    sd_z   = sd / sei;
  }
  double log_normalizer = 0;

  if (kernel_mode == SELKERNEL_STEP ||
      (kernel_mode == SELKERNEL_STEP_PHACK_POWER && !use_phack)) {
    log_normalizer = cpp_selnorm_step_log_norm(
      mean, sd, sei, omega, data, omega_stride, false
    );
  } else if (kernel_mode == SELKERNEL_STEP_PHACK_POWER) {
    const double log_beta = use_phack ?
      phack_log_beta(alpha, q, data, mean_z, sd_z) : -INFINITY;
    log_normalizer = combined_log_normalizer(
      omega, use_phack ? alpha : 0, log_beta, use_phack ? q : 0,
      data, mean_z, sd_z, omega_stride
    );
  }

  if (!std::isfinite(log_normalizer)) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  return log_normalizer;
}


bool cpp_selnorm_step_has_transitions(
  const double *omega, const SelNormKernelData &data, int omega_stride)
{
  bool changed = false;
  for (int bin = 0; bin + 1 < data.n_bins; ++bin) {
    changed = changed || (std::isfinite(data.z_lower[bin]) &&
      omega[bin * omega_stride] != omega[(bin + 1) * omega_stride]);
  }
  return changed;
}

bool cpp_selnorm_step_rule_resolves_transitions(
  const double *nodes, int offset, int order,
  const double *mean, const double *residual_sd, const double *loading,
  int dimension, int rank, const double *selection_se,
  const double *omega, const SelNormKernelData &data, int omega_stride,
  double width_scale, const double *axis_width_scales)
{
  const bool changed = cpp_selnorm_step_has_transitions(omega, data, omega_stride);
  if (!changed || rank == 0) return true;
  if (nodes == nullptr || order < 2 || offset < 0 ||
      !(width_scale > 0.0) || !std::isfinite(width_scale)) return false;
  const double *z = nodes + offset;
  // Axes are coupled only through a row that loads on two or more of them; the
  // central node spacing is needed for no other case.
  bool any_coupled = false;
  for (int row = 0; row < dimension && !any_coupled; ++row) {
    int loaded_axes = 0;
    for (int axis = 0; axis < rank; ++axis) {
      loaded_axes += loading[row + dimension * axis] != 0.0;
    }
    any_coupled = loaded_axes >= 2;
  }
  double coupled_gap = 0.0;
  for (int point = 0; point < order; ++point) {
    if (!std::isfinite(z[point]) || (point > 0 && !(z[point] > z[point - 1]))) return false;
    if (any_coupled && point > 0 && z[point - 1] <= 3.0 && z[point] >= -3.0) {
      coupled_gap = std::max(coupled_gap, z[point] - z[point - 1]);
    }
  }
  for (int axis = 0; axis < rank; ++axis) {
    const double axis_width_scale = axis_width_scales == nullptr ?
      width_scale : axis_width_scales[axis];
    if (!(axis_width_scale > 0.0) || !std::isfinite(axis_width_scale)) return false;
    bool coupled = false;
    for (int row = 0; any_coupled && row < dimension; ++row) {
      if (loading[row + dimension * axis] == 0.0) continue;
      for (int other = 0; other < rank; ++other) {
        coupled = coupled || (other != axis && loading[row + dimension * other] != 0.0);
      }
    }
    for (int row = 0; row < dimension; ++row) {
      const double coefficient = loading[row + dimension * axis];
      if (coefficient == 0.0) continue;
      if (!std::isfinite(coefficient) || !(residual_sd[row] > 0.0) ||
          !std::isfinite(residual_sd[row]) || !std::isfinite(mean[row])) return false;
      if (coupled) {
        if (!(coupled_gap > 0.0) ||
            coupled_gap * std::fabs(coefficient) > axis_width_scale * residual_sd[row]) return false;
        continue;
      }
      for (int bin = 0; bin + 1 < data.n_bins; ++bin) {
        if (!std::isfinite(data.z_lower[bin]) ||
            omega[bin * omega_stride] == omega[(bin + 1) * omega_stride]) continue;
        const double center = (coefficient < 0.0 ? -1.0 : 1.0) * stable_affine_score(
          data.effect_sign * data.z_lower[bin], selection_se[row], mean[row], std::fabs(coefficient));
        if (std::isnan(center)) return false;
        // Exterior transitions remain owned by the existing tail gates.
        if (center <= z[0] || center >= z[order - 1]) continue;
        // The nodes are strictly increasing and the center lies strictly
        // inside them: the first node not below it has index 1 .. order - 1.
        const int upper = static_cast<int>(std::lower_bound(z, z + order, center) - z);
        double gap = z[upper] - z[upper - 1];
        if (z[upper] == center && upper + 1 < order) {
          gap = std::max(gap, z[upper + 1] - z[upper]);
        }
        if (gap * std::fabs(coefficient) > axis_width_scale * residual_sd[row]) return false;
      }
    }
  }
  return true;
}

double cpp_selnorm_step_log_norm(
  double mean,
  double sd,
  double sei,
  const double *omega,
  const SelNormKernelData &data,
  int omega_stride,
  bool validate_omega)
{
  if (data.n_bins < 1 || omega_stride < 1 || !(sd > 0) || !std::isfinite(sd) ||
      !(sei > 0) || !std::isfinite(sei) || !std::isfinite(mean) ||
      !(data.effect_sign == 1 || data.effect_sign == -1) ||
      (validate_omega && !validate_omega_values(omega, data, omega_stride))) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  if (data.trusted_step_partition && data.telescope_probabilities) {
    double omega_last = 0;
    double normalizer = 0;
    if (step_normalizer_trusted_telescoping(
          omega, data, data.effect_sign * mean, sd, sei, omega_stride,
          NULL, NULL, &omega_last, &normalizer
        )) {
      return std::log(normalizer);
    }

  }

  return step_log_normalizer_score_space(
    omega, data, data.effect_sign * mean, sd, sei, omega_stride
  );
}

double cpp_selnorm_kernel_cdf(
  double q,
  double mean,
  double sd,
  double sei,
  const double *omega,
  double alpha,
  int phack_kind,
  int kernel_mode,
  const SelNormKernelData &data,
  int omega_stride,
  bool lower_tail,
  bool validate_omega)
{
  double log_lower;
  double log_upper;
  cpp_selnorm_kernel_log_tail_pair(
    q, mean, sd, sei, omega, alpha, phack_kind, kernel_mode, data,
    &log_lower, &log_upper, omega_stride, validate_omega
  );
  const double log_probability = lower_tail ? log_lower : log_upper;
  if (std::isnan(log_probability)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  return probability_from_log_ratio(log_probability, 0);
}

bool cpp_selnorm_step_cdf_plan(
  double mean,
  double sd,
  double sei,
  const double *omega,
  const SelNormKernelData &data,
  double *lower_score,
  double *upper_score,
  double *log_weight,
  int *n_groups,
  int omega_stride,
  bool validate_omega)
{
  *n_groups = 0;
  if (!(sd > 0) || !std::isfinite(sd) ||
      !(sei > 0) || !std::isfinite(sei) ||
      !std::isfinite(mean) ||
      !(data.effect_sign == 1 || data.effect_sign == -1) ||
      (validate_omega &&
       !validate_omega_values(omega, data, omega_stride))) {
    return false;
  }

  const double signed_mean = data.effect_sign * mean;

  for (int b = 0; b < data.n_bins; ) {
    const double w = omega_at(omega, b + 1, omega_stride);
    int last = b;

    if (data.trusted_step_partition) {
      while (last + 1 < data.n_bins &&
             omega_at(omega, last + 2, omega_stride) == w) {
        ++last;
      }
    }

    if (w > 0) {
      const double lower_z = data.trusted_step_partition ?
        data.z_lower[last] : data.z_lower[b];
      const double upper_z = data.z_upper[b];
      const double lower = stable_affine_score(
        lower_z, sei, signed_mean, sd
      );
      const double upper = stable_affine_score(
        upper_z, sei, signed_mean, sd
      );
      if (std::isnan(lower) || std::isnan(upper) || !(lower < upper)) {
        return false;
      }

      const int group = *n_groups;
      lower_score[group] = lower;
      upper_score[group] = upper;
      log_weight[group]  = std::log(w);
      ++(*n_groups);
    } else if (w < 0 || std::isnan(w)) {
      return false;
    }

    b = data.trusted_step_partition ? last + 1 : b + 1;
  }

  return *n_groups > 0;
}


// One normalizer into a node product; false when the product left its range.
static inline bool multiply_step_normalizer(long double &product, double normalizer)
{
  product *= static_cast<long double>(normalizer);
  return selnorm_direct_product_usable(product);
}

#if !SELNORM_LONG_DOUBLE_HAS_RANGE
static inline bool multiply_step_normalizer(SelNormScaledProduct &product, double normalizer)
{
  product *= normalizer;
  return selnorm_node_product_usable(product);
}
#endif

// Mean and product arrays are contiguous (stride one) across this batch.
// SELNORM_TAIL_MAX_BINS bounds changed boundaries, rather than the bin count.
// Telescoped step normalizers for a whole quadrature batch. For one row the
// cutoff scores are affine in the quadrature location, so the row's scale and
// scaled cutoffs hoist out of the loop and every tail is evaluated through the
// batched kernel. Returns false without a usable result whenever the row's
// geometry or any normalizer falls outside the direct form, and the caller's
// unchanged log-scale evaluator takes over. `scalar_tail` evaluates the tails
// in the scalar lane (the tests of the star path's telescoped batch).
template <class Product>
bool step_normalizer_batch_telescoping(
  const double *mean, std::size_t count, double sd, double sei,
  const double *omega, const SelNormKernelData &data, Product *product,
  bool scalar_tail = false)
{
  if (!data.trusted_step_partition || !data.telescope_probabilities ||
      data.n_bins < 1) {
    return false;
  }
  const double last = omega[data.n_bins - 1];
  if (!std::isfinite(last)) return false;
  const double inverse_sd = data.effect_sign / sd;
  if (!std::isfinite(inverse_sd)) return false;

  // Scaled cutoffs and weight differences are fixed over the whole batch.
  int boundaries = 0;
  double offset[SELNORM_TAIL_MAX_BINS];
  double difference[SELNORM_TAIL_MAX_BINS];
  if (data.n_bins - 1 > SELNORM_TAIL_MAX_BINS) return false;
  for (int bin = 0; bin < data.n_bins - 1; ++bin) {
    const double step = omega[bin] - omega[bin + 1];
    if (!std::isfinite(step)) return false;
    if (step == 0.0) continue;
    const double scaled = data.z_lower[bin] * sei / sd;
    if (!std::isfinite(scaled)) return false;
    offset[boundaries] = scaled;
    difference[boundaries] = step;
    ++boundaries;
  }

  const std::size_t block = 256;
  double tail[block];
  double normalizer[block];
  double magnitude[block];
  for (std::size_t start = 0; start < count; start += block) {
    const std::size_t size = std::min(block, count - start);
    for (std::size_t index = 0; index < size; ++index) {
      if (!std::isfinite(mean[start + index])) return false;
      normalizer[index] = last;
      magnitude[index] = std::abs(last);
    }
    for (int bin = 0; bin < boundaries; ++bin) {
      selnorm_tail::upper_tail_affine(mean + start, size, offset[bin],
                                      inverse_sd, tail, scalar_tail);
      for (std::size_t index = 0; index < size; ++index) {
        const double contribution = difference[bin] * tail[index];
        normalizer[index] += contribution;
        magnitude[index] += std::abs(contribution);
      }
    }
    for (std::size_t index = 0; index < size; ++index) {
      const double value = normalizer[index];
      if (!std::isfinite(value) ||
          !(value > std::numeric_limits<double>::min()) ||
          !(value > 1e-8 * magnitude[index])) {
        return false;
      }
      if (!multiply_step_normalizer(product[start + index], value)) return false;
    }
  }
  return true;
}


template <class Product>
static bool step_normalizer_product(
  const double *mean, std::size_t count, double sd, double sei,
  const double *omega, const SelNormKernelData &data, Product *product)
{
  if (!(sd > 0) || !std::isfinite(sd) ||
      !(sei > 0) || !std::isfinite(sei) || !data.trusted_step_partition ||
      !data.telescope_probabilities || data.n_bins < 1 ||
      !(data.effect_sign == 1 || data.effect_sign == -1)) {
    return false;
  }
  if (data.bounded_cdf && data.n_bins == 2 &&
      std::isfinite(data.z_lower[0]) && std::isfinite(omega[1])) {
    // These weights and their difference are fixed over every quadrature node.
    const bool bounded = data.bounded_cdf &&
      omega[0] >= std::numeric_limits<double>::min() &&
      omega[1] >= std::numeric_limits<double>::min() &&
      std::isfinite(omega[0]) && std::isfinite(omega[1]);
    const double last = bounded ? std::min(omega[0], omega[1]) : omega[1];
    const double difference = bounded ? std::max(omega[0], omega[1]) - last : omega[0] - last;
    const double direction = bounded && omega[0] < omega[1] ? -1.0 : 1.0;
    const double absolute_last = std::abs(last);
    // Keep the original direct/log routing at the strict normal-minimum floor.
    const bool bounded_tail = bounded && last > std::numeric_limits<double>::min();
    for (std::size_t i = 0; i < count; ++i) {
      if (!std::isfinite(mean[i])) return false;
      const double score = stable_affine_score(
        data.z_lower[0], sei, data.effect_sign * mean[i], sd
      );
      double probability;
      if (bounded_tail && std::isfinite(score) && std::abs(score) >= 8.0) {
        // Q(8) <= phi(8)/8 < 2^-35 < the existing absolute CDF error.
        // This disjoint tail region keeps that same uniform error bound;
        // it need not reproduce the ordinary erfc result bit for bit.
        probability = direction * score > 0.0 ? 0.0 : 1.0;
      } else if (!bounded || !selnorm_cdf_table::evaluate(-direction * score, &probability)) {
        probability = 0.5 * std::erfc(direction * score * M_SQRT1_2);
      }
      const double contribution = difference * probability;
      const double normalizer = last + contribution;
      if (!std::isfinite(normalizer) ||
          !(normalizer > std::numeric_limits<double>::min()) ||
          !(normalizer > 1e-8 * (absolute_last + std::abs(contribution)))) {
        return false;
      }
      if (!multiply_step_normalizer(product[i], normalizer)) return false;
    }
    return true;
  }
  std::vector<Product> attempted_product(product, product + count);
  if (step_normalizer_batch_telescoping(mean, count, sd, sei, omega, data,
                                       attempted_product.data())) {
    std::copy(attempted_product.begin(), attempted_product.end(), product);
    return true;
  }

  for (std::size_t i = 0; i < count; ++i) {
    if (!std::isfinite(mean[i])) return false;
    double omega_last = 0.0;
    double normalizer = 0.0;
    if (!step_normalizer_trusted_telescoping(
          omega, data, data.effect_sign * mean[i], sd, sei, 1,
          nullptr, nullptr, &omega_last, &normalizer)) {
      return false;
    }
    if (!multiply_step_normalizer(product[i], normalizer)) return false;
  }
  return true;
}

bool cpp_selnorm_step_normalizer_product(
  const double *mean, std::size_t count, double sd, double sei,
  const double *omega, const SelNormKernelData &data, long double *product)
{
  return step_normalizer_product(mean, count, sd, sei, omega, data, product);
}

#if !SELNORM_LONG_DOUBLE_HAS_RANGE
bool cpp_selnorm_step_normalizer_product(
  const double *mean, std::size_t count, double sd, double sei,
  const double *omega, const SelNormKernelData &data, SelNormScaledProduct *product)
{
  return step_normalizer_product(mean, count, sd, sei, omega, data, product);
}
#endif

bool cpp_selnorm_step_normalizer_batch(const double *mean, std::size_t count, double sd, double sei,
  const double *omega, const SelNormKernelData &data, bool scalar_tail, double *normalizer)
{
  // A product of one takes each normalizer exactly.
  std::vector<long double> product(count, 1.0L);
  if (!step_normalizer_batch_telescoping(mean, count, sd, sei, omega, data, product.data(), scalar_tail)) {
    return false;
  }
  for (std::size_t i = 0; i < count; ++i) normalizer[i] = static_cast<double>(product[i]);
  return true;
}

void SelNormDoubleProducts::build(
  const double *residual_sd, const double *selection_se, int rows,
  const double *omega, const SelNormKernelData &data)
{
  usable_ = false;
  if (rows < 1 || !data.trusted_step_partition || !data.telescope_probabilities ||
      data.n_bins < 1 || data.bounded_cdf ||
      !(data.effect_sign == 1 || data.effect_sign == -1) ||
      data.n_bins - 1 > SELNORM_TAIL_MAX_BINS) {
    return;
  }
  double smallest = std::numeric_limits<double>::infinity();
  for (int bin = 0; bin < data.n_bins; ++bin) {
    if (!std::isfinite(omega[bin]) || omega[bin] < 0.0) return;
    if (omega[bin] > 0.0) smallest = std::min(smallest, omega[bin]);
  }
  if (!std::isfinite(smallest) ||
      static_cast<double>(rows) * std::log2(smallest) < -960.0) {
    return;
  }

  // The changed boundaries and weight differences of
  // step_normalizer_batch_telescoping, and per row the inverse residual SD and
  // the scaled cutoffs.
  const double last = omega[data.n_bins - 1];
  if (!std::isfinite(last)) return;
  last_ = last;
  boundaries_ = 0;
  int changed[SELNORM_TAIL_MAX_BINS];
  for (int bin = 0; bin < data.n_bins - 1; ++bin) {
    const double step = omega[bin] - omega[bin + 1];
    if (!std::isfinite(step)) return;
    if (step == 0.0) continue;
    difference_[boundaries_] = step;
    changed[boundaries_] = bin;
    ++boundaries_;
  }
  row_stride_ = 1 + boundaries_;
  rows_.assign(static_cast<std::size_t>(rows) * row_stride_, 0.0);
  for (int row = 0; row < rows; ++row) {
    const double sd = residual_sd[row];
    const double sei = selection_se[row];
    if (!(sd > 0) || !std::isfinite(sd) || !(sei > 0) || !std::isfinite(sei)) return;
    const double inverse_sd = data.effect_sign / sd;
    if (!std::isfinite(inverse_sd)) return;
    double *constants = rows_.data() + static_cast<std::size_t>(row) * row_stride_;
    constants[0] = inverse_sd;
    for (int k = 0; k < boundaries_; ++k) {
      const double scaled = data.z_lower[changed[k]] * sei / sd;
      if (!std::isfinite(scaled)) return;
      constants[1 + k] = scaled;
    }
  }
  usable_ = true;
}

bool SelNormDoubleProducts::multiply(
  int row, const double *mean, std::size_t count, double *product,
  double *normalizer) const
{
  const double *constants = rows_.data() + static_cast<std::size_t>(row) * row_stride_;
  const double inverse_sd = constants[0];
  const double last = last_;
  const double absolute_last = std::abs(last);
  const std::size_t block = 256;
  double tail[block];
  double magnitude[block];
  // The normalizers of the changed boundaries, block by block into the
  // caller's workspace, each block checked (those of the batch routine and a
  // finite location) as soon as it is complete.
  for (std::size_t start = 0; start < count; start += block) {
    const std::size_t size = std::min(block, count - start);
    const double *location = mean + start;
    double *value = normalizer + start;
    if (boundaries_ == 1) {
      if (!selnorm_tail::single_boundary_normalizers(location, size, constants[1],
            inverse_sd, last, difference_[0], value, tail, magnitude)) return false;
      continue;
    }
    std::fill(value, value + size, last);
    std::fill(magnitude, magnitude + size, absolute_last);
    for (int bin = 0; bin < boundaries_; ++bin) {
      selnorm_tail::upper_tail_affine(location, size, constants[1 + bin], inverse_sd, tail);
      selnorm_tail::accumulate_boundary(tail, size, difference_[bin], value, magnitude);
    }
    if (!selnorm_tail::validate_normalizers(location, value, magnitude, size)) return false;
  }
  return selnorm_tail::multiply_products(normalizer, count, product);
}

bool cpp_selnorm_step_cdf_telescope_plan(
  double mean,
  double sd,
  double sei,
  const double *omega,
  const SelNormKernelData &data,
  double *boundary_tail,
  double *omega_diff,
  double *omega_last,
  double *normalizer,
  int omega_stride,
  bool validate_omega)
{
  if (!(sd > 0) || !std::isfinite(sd) ||
      !(sei > 0) || !std::isfinite(sei) ||
      !std::isfinite(mean) || !data.trusted_step_partition ||
      !data.telescope_probabilities || data.n_bins < 1 ||
      !(data.effect_sign == 1 || data.effect_sign == -1) ||
      (validate_omega &&
       !validate_omega_values(omega, data, omega_stride))) {
    return false;
  }

  return step_normalizer_trusted_telescoping(
    omega, data, data.effect_sign * mean, sd, sei, omega_stride,
    boundary_tail, omega_diff, omega_last, normalizer
  );
}

double cpp_selnorm_step_cdf_from_telescope_plan(
  double q,
  double mean,
  double sd,
  double sei,
  const SelNormKernelData &data,
  const double *boundary_tail,
  const double *omega_diff,
  double omega_last,
  double normalizer,
  bool lower_tail)
{
  if (!(sd > 0) || !std::isfinite(sd) ||
      !(sei > 0) || !std::isfinite(sei) ||
      !std::isfinite(mean) || std::isnan(q) ||
      !data.trusted_step_partition || !data.telescope_probabilities ||
      data.n_bins < 1 || !(normalizer > 0) ||
      !std::isfinite(normalizer) ||
      !(data.effect_sign == 1 || data.effect_sign == -1)) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  const double signed_q    = data.effect_sign * q;
  const double signed_mean = data.effect_sign * mean;
  const double q_score     = stable_normal_score(
    signed_q, signed_mean, sd
  );
  double q_cdf;
  double q_tail;
  cdf_tail_at(q_score, &q_cdf, &q_tail);
  if (!std::isfinite(q_tail) || !std::isfinite(q_cdf)) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  const bool signed_lower_tail = data.effect_sign == 1 ?
    lower_tail : !lower_tail;
  double requested = omega_last *
    (signed_lower_tail ? q_cdf : q_tail);

  for (int b = 0; b < data.n_bins - 1; ++b) {
    const double boundary = data.z_lower[b] * sei;
    double contribution;
    if (signed_q != boundary && std::abs(signed_q - boundary) / sd <= 1e-5) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    if (signed_lower_tail) {
      contribution = 0;
      if (signed_q > boundary) {
        const double interval = boundary_tail[b] - q_tail;
        if (!(interval > 0)) {
          return std::numeric_limits<double>::quiet_NaN();
        }
        contribution = omega_diff[b] * interval;
      }
    } else {
      contribution = omega_diff[b] *
        (signed_q >= boundary ? q_tail : boundary_tail[b]);
    }
    requested += contribution;
  }

  if (!std::isfinite(requested) || requested < 0 || requested > normalizer) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  const double probability = requested / normalizer;
  return std::isfinite(probability) && probability >= 0 && probability <= 1 ?
    probability : std::numeric_limits<double>::quiet_NaN();
}

double cpp_selnorm_step_cdf_from_plan(
  double q,
  double mean,
  double sd,
  double sei,
  const SelNormKernelData &data,
  const double *lower_score,
  const double *upper_score,
  const double *log_weight,
  int n_groups,
  bool lower_tail,
  const double *omega, int omega_stride)
{
  if (!(sd > 0) || !std::isfinite(sd) ||
      !(sei > 0) || !std::isfinite(sei) ||
      !std::isfinite(mean) || std::isnan(q) || n_groups < 1 ||
      !(data.effect_sign == 1 || data.effect_sign == -1)) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  const double signed_q    = data.effect_sign * q;
  const double signed_mean = data.effect_sign * mean;
  const double q_score     = stable_normal_score(
    signed_q, signed_mean, sd
  );
  double signed_log_lower;
  double signed_log_upper;
  if (!step_log_tail_pair_from_plan(
        q_score, lower_score, upper_score, log_weight, n_groups,
        &signed_log_lower, &signed_log_upper
      )) {
    // The score-only plan cannot recover the width of a cut-adjacent slice.
    return cpp_selnorm_kernel_cdf(q, mean, sd, sei, omega, 0, 0, SELKERNEL_STEP,
                                  data, omega_stride, lower_tail, false);
  }

  const double log_lower = data.effect_sign == 1 ?
    signed_log_lower : signed_log_upper;
  const double log_upper = data.effect_sign == 1 ?
    signed_log_upper : signed_log_lower;
  return probability_from_log_ratio(
    lower_tail ? log_lower : log_upper, 0
  );
}

void cpp_selnorm_kernel_log_tail_pair(
  double q,
  double mean,
  double sd,
  double sei,
  const double *omega,
  double alpha,
  int phack_kind,
  int kernel_mode,
  const SelNormKernelData &data,
  double *log_lower,
  double *log_upper,
  int omega_stride,
  bool validate_omega)
{
  const double nan = std::numeric_limits<double>::quiet_NaN();
  *log_lower = nan;
  *log_upper = nan;
  if (!(sd > 0) || !std::isfinite(sd) ||
      !(sei > 0) || !std::isfinite(sei) ||
      !std::isfinite(mean) || std::isnan(q) ||
      !valid_kernel_mode(kernel_mode) ||
      !(data.effect_sign == 1 || data.effect_sign == -1) ||
      !valid_phack_kind(phack_kind) ||
      !valid_phack_kind(data.q)) {
    return;
  }

  if (kernel_mode == SELKERNEL_NORMAL) {
    const double score = stable_normal_score(q, mean, sd);
    *log_lower = pnorm(score, 0, 1, true, true);
    *log_upper = pnorm(score, 0, 1, false, true);
    return;
  }

  const bool use_phack = (kernel_mode == SELKERNEL_PHACK_POWER ||
    kernel_mode == SELKERNEL_STEP_PHACK_POWER) && phack_kind > 0 && alpha > 0;
  if (use_phack) {
    return;
  }
  if (kernel_mode == SELKERNEL_PHACK_POWER) {
    const double score = stable_normal_score(q, mean, sd);
    *log_lower = pnorm(score, 0, 1, true, true);
    *log_upper = pnorm(score, 0, 1, false, true);
    return;
  }

  if (validate_omega && !validate_omega_values(omega, data, omega_stride)) {
    return;
  }

  const double signed_q    = data.effect_sign * q;
  const double signed_mean = data.effect_sign * mean;
  const double q_score     = stable_normal_score(signed_q, signed_mean, sd);
  double signed_log_lower;
  double signed_log_upper;
  if (!step_log_tail_pair_logspace(
    omega, data, signed_q, q_score, signed_mean, sd, sei, omega_stride,
    data.trusted_step_partition, &signed_log_lower, &signed_log_upper
  )) {
    return;
  }

  if (data.effect_sign == 1) {
    *log_lower = signed_log_lower;
    *log_upper = signed_log_upper;
  } else {
    *log_lower = signed_log_upper;
    *log_upper = signed_log_lower;
  }
}

void cpp_selnorm_kernel_moments(
  double mean,
  double sd,
  double sei,
  const double *omega,
  double alpha,
  int phack_kind,
  int kernel_mode,
  const SelNormKernelData &data,
  double *moment_mean,
  double *moment_second,
  int omega_stride,
  bool validate_omega,
  double *moment_variance)
{
  *moment_mean   = std::numeric_limits<double>::quiet_NaN();
  *moment_second = std::numeric_limits<double>::quiet_NaN();
  if (moment_variance != NULL) {
    *moment_variance = std::numeric_limits<double>::quiet_NaN();
  }

  if (!std::isfinite(mean) || !std::isfinite(sd) ||
      !std::isfinite(sei) || !(sd > 0) || !(sei > 0) ||
      !valid_kernel_mode(kernel_mode) ||
      !(data.effect_sign == 1 || data.effect_sign == -1) ||
      !valid_phack_kind(phack_kind) ||
      !valid_phack_kind(data.q)) {
    return;
  }

  if (kernel_mode == SELKERNEL_NORMAL) {
    const double second = sd * sd + mean * mean;
    if (moment_variance == NULL && !std::isfinite(second)) {
      return;
    }
    *moment_mean   = mean;
    if (std::isfinite(second)) {
      *moment_second = second;
    }
    if (moment_variance != NULL) {
      *moment_variance = sd * sd;
    }
    return;
  }

  const bool use_phack = (kernel_mode == SELKERNEL_PHACK_POWER ||
    kernel_mode == SELKERNEL_STEP_PHACK_POWER) && phack_kind > 0 && alpha > 0;
  if (use_phack) {
    return;
  }
  if (kernel_mode == SELKERNEL_PHACK_POWER) {
    const double second = sd * sd + mean * mean;
    if (moment_variance == NULL && !std::isfinite(second)) {
      return;
    }
    *moment_mean   = mean;
    if (std::isfinite(second)) {
      *moment_second = second;
    }
    if (moment_variance != NULL) {
      *moment_variance = sd * sd;
    }
    return;
  }

  if (validate_omega && !validate_omega_values(omega, data, omega_stride)) {
    return;
  }

  const double signed_mean = data.effect_sign * mean;
  double max_log_weight = -INFINITY;
  const double log_normalizer = step_log_normalizer_score_space(
    omega, data, signed_mean, sd, sei, omega_stride, -INFINITY, INFINITY, &max_log_weight);
  if (!std::isfinite(log_normalizer)) {
    return;
  }
  // Measure mass relative to the largest weight. Below the predictive
  // summary's 1e-280 floor a subnormal bin can affect normalized moments.
  if (log_normalizer - max_log_weight < std::log(1e-280)) {
    double location, variance;
    if (!step_rare_moments(omega, data, signed_mean, sd, sei, omega_stride,
                           location, variance)) return;
    const double second = std::fma(location, location, variance);
    if (!moment_variance && !std::isfinite(second)) return;
    *moment_mean = data.effect_sign * location;
    if (moment_variance) *moment_variance = variance;
    if (std::isfinite(second)) *moment_second = second;
    return;
  }

  double denom;
  double signed_first;
  double signed_second;
  double centered_first;
  double centered_second;

  if (!(moment_variance == NULL && data.trusted_step_partition &&
        data.telescope_probabilities &&
        step_moments_trusted_telescoping(
          omega, data, signed_mean, sd, sei, omega_stride,
          &denom, &signed_first, &signed_second
        ))) {
    step_moments_partition(
      omega, data, signed_mean, sd, sei, omega_stride,
      data.trusted_step_partition, &denom, &signed_first, &signed_second,
      moment_variance == NULL ? NULL : &centered_first,
      moment_variance == NULL ? NULL : &centered_second
    );
  }

  if ((!std::isfinite(denom) || !std::isfinite(signed_first) || !std::isfinite(signed_second) ||
       (moment_variance && (!std::isfinite(centered_first) || !std::isfinite(centered_second)))) &&
      scaled_step_moments(omega, data, signed_mean, sd, sei, omega_stride, log_normalizer,
                          moment_mean, moment_second, moment_variance)) return;

  if (!std::isfinite(denom) || !(denom > 0) ||
      !std::isfinite(signed_first) ||
      (moment_variance == NULL &&
       (!std::isfinite(signed_second) || signed_second < 0))) {
    return;
  }

  if (moment_variance != NULL) {
    if (!std::isfinite(centered_first) ||
        !std::isfinite(centered_second) || centered_second < 0) {
      return;
    }
    const double centered_mean = centered_first / denom;
    const double result_mean =
      data.effect_sign * (signed_mean + centered_mean);
    const double result_variance =
      centered_second / denom - centered_mean * centered_mean;
    if (!std::isfinite(result_mean) || !std::isfinite(result_variance) ||
        result_variance < 0) {
      return;
    }
    *moment_mean     = result_mean;
    *moment_variance = result_variance;
    if (std::isfinite(signed_second) && signed_second >= 0) {
      const double result_second = signed_second / denom;
      if (std::isfinite(result_second) && result_second >= 0) {
        *moment_second = result_second;
      }
    }
  } else {
    const double result_mean = data.effect_sign * signed_first / denom;
    const double result_second = signed_second / denom;
    if (!std::isfinite(result_mean) || !std::isfinite(result_second) ||
        result_second < 0) {
      return;
    }
    *moment_mean   = result_mean;
    *moment_second = result_second;
  }
}

namespace {

// One standard normal score with both tails and its density.
struct SharedNormalPoint {
  double score;
  double cdf;
  double tail;
  double phi;
  double score_phi;
};

SharedNormalPoint shared_normal_point(double score)
{
  SharedNormalPoint point;
  point.score = score;
  cdf_tail_at(score, &point.cdf, &point.tail);
  point.phi = std_phi(score);
  point.score_phi = score * point.phi;
  if (!std::isfinite(point.score_phi)) {
    point.score_phi = 0;
  }
  return point;
}

// Standard normal probability of [lower, upper] from the endpoints' shared
// tails. An interval inside either side of zero subtracts its smaller tails;
// one that touches or contains zero uses erf, whose terms do not cancel
// (as interval_log_prob() does). `operand` receives the magnitude of the
// subtracted values, which bounds the rounding error of the result. NaN marks
// a difference that rounding left negative.
double shared_interval_probability(const SharedNormalPoint &lower,
                                   const SharedNormalPoint &upper,
                                   double *operand)
{
  *operand = 0;
  if (!(lower.score < upper.score)) {
    return 0;
  }
  double probability;
  if (lower.score > 0) {
    probability = lower.tail - upper.tail;
    *operand    = lower.tail;
  } else if (upper.score < 0) {
    probability = upper.cdf - lower.cdf;
    *operand    = upper.cdf;
  } else {
    const double upper_erf = std::isinf(upper.score) ? 1.0 :
      std::erf(upper.score * M_SQRT1_2);
    const double lower_erf = std::isinf(lower.score) ? -1.0 :
      std::erf(lower.score * M_SQRT1_2);
    probability = 0.5 * (upper_erf - lower_erf);
    *operand    = probability;
  }
  return probability >= 0 && std::isfinite(probability) ?
    probability : std::numeric_limits<double>::quiet_NaN();
}

// Normalized paired log tails from the two tail masses, without forming a
// ratio that could overflow: each tail is taken relative to the larger mass.
void shared_log_tail_pair(double lower_mass, double upper_mass,
                          double *log_lower, double *log_upper)
{
  if (lower_mass == 0) {
    *log_lower = -INFINITY;
    *log_upper = 0;
  } else if (upper_mass == 0) {
    *log_lower = 0;
    *log_upper = -INFINITY;
  } else if (upper_mass <= lower_mass) {
    const double ratio = upper_mass / lower_mass;
    *log_lower = -std::log1p(ratio);
    *log_upper = std::log(upper_mass) - std::log(lower_mass) - std::log1p(ratio);
  } else {
    const double ratio = lower_mass / upper_mass;
    *log_lower = std::log(lower_mass) - std::log(upper_mass) - std::log1p(ratio);
    *log_upper = -std::log1p(ratio);
  }
}

// The shared step evaluation in the signed direction. Returns false when the
// tails need the log-space kernel: a nonpositive or unavailable mass, a tail
// whose mass is close to the underflow range of probability space, or weights
// large enough that a bin probability lost to underflow could matter.
// `moments_resolved` is false when the centered moments lose more than four
// digits to cancellation (a narrow interval carrying the mass, relative to
// the operands it is formed from); the partition-moment kernel then supplies
// them.
bool step_predictive_summary_shared(const double *omega,
                                    const SelNormKernelData &data,
                                    double signed_q, double q_score, double signed_mean,
                                    double sd, double sei, int omega_stride,
                                    double *log_lower, double *log_upper,
                                    double *centered_mean,
                                    double *centered_variance,
                                    bool *moments_resolved)
{
  // Masses below this stay in probability space only far from underflow.
  const double minimum_mass = 1e-280;
  // Absolute error, per unit weight, of a bin's probability and density terms
  // whose operands fall below the normal range (rounded to subnormal values
  // or to zero; the score-density terms carry |score| < 40 there).
  const double underflow_error = 128 * std::numeric_limits<double>::min();
  // Largest admitted ratio of the moments' operand scale to the variance.
  const double maximum_cancellation = 1e4;
  *moments_resolved = false;
  const SharedNormalPoint query = shared_normal_point(q_score);
  SharedNormalPoint upper = shared_normal_point(INFINITY);
  double weight_total = 0;
  double lower_mass   = 0;
  double upper_mass   = 0;
  double first        = 0;
  double second       = 0;
  double first_scale  = 0;
  double second_scale = 0;
  bool lower_support  = false;
  bool upper_support  = false;

  for (int b = 0; b < data.n_bins; ) {
    const double w = omega_at(omega, b + 1, omega_stride);
    int last = b;
    while (last + 1 < data.n_bins &&
           omega_at(omega, last + 2, omega_stride) == w) {
      ++last;
    }
    if (!(w >= 0) || !std::isfinite(w)) {
      return false;
    }

    const SharedNormalPoint lower = last + 1 == data.n_bins ?
      shared_normal_point(-INFINITY) :
      shared_normal_point(stable_affine_score(
        data.z_lower[last], sei, signed_mean, sd
      ));
    if (std::isnan(lower.score) || !(lower.score < upper.score)) {
      return false;
    }
    if (near_step_cut(q_score, lower.score) &&
        (signed_q != data.z_lower[last] * sei || q_score != lower.score)) {
      return false;
    }

    if (w > 0) {
      double operand;
      double unused;
      const double probability = shared_interval_probability(
        lower, upper, &operand
      );
      if (std::isnan(probability)) {
        return false;
      }
      weight_total += w;
      if (query.score <= lower.score) {
        upper_mass   += w * probability;
        upper_support = true;
      } else if (query.score >= upper.score) {
        lower_mass   += w * probability;
        lower_support = true;
      } else {
        const double below = shared_interval_probability(lower, query, &unused);
        const double above = shared_interval_probability(query, upper, &unused);
        if (std::isnan(below) || std::isnan(above)) {
          return false;
        }
        lower_mass   += w * below;
        upper_mass   += w * above;
        lower_support = true;
        upper_support = true;
      }
      first        += w * (lower.phi - upper.phi);
      second       += w * (probability + lower.score_phi - upper.score_phi);
      first_scale  += w * (lower.phi + upper.phi);
      second_scale += w * (operand + std::abs(lower.score_phi) +
                           std::abs(upper.score_phi));
    }

    upper = lower;
    b = last + 1;
  }

  if ((lower_support && !(lower_mass >= minimum_mass)) ||
      (upper_support && !(upper_mass >= minimum_mass)) ||
      !std::isfinite(lower_mass) || !std::isfinite(upper_mass) ||
      !std::isfinite(first) || !std::isfinite(second) ||
      !std::isfinite(first_scale) || !std::isfinite(second_scale)) {
    return false;
  }
  // A bin whose probability underflowed can still carry a tail when its
  // weight is large enough; such a cell is evaluated in log space. Weights
  // bounded by one never reach this with masses above `minimum_mass`.
  const double underflow_floor = underflow_error * weight_total;
  const double epsilon = std::numeric_limits<double>::epsilon();
  if ((lower_support && !(underflow_floor <= epsilon * lower_mass)) ||
      (upper_support && !(underflow_floor <= epsilon * upper_mass))) {
    return false;
  }

  const double normalizer = lower_mass + upper_mass;
  if (!(normalizer >= minimum_mass) || !std::isfinite(normalizer)) {
    return false;
  }
  shared_log_tail_pair(lower_mass, upper_mass, log_lower, log_upper);
  if (std::isnan(*log_lower) || std::isnan(*log_upper)) {
    return false;
  }

  const double mean_score     = first / normalizer;
  const double variance_score = second / normalizer - mean_score * mean_score;
  const double mean_scale     = first_scale / normalizer;
  const double variance_scale = second_scale / normalizer +
    2 * std::abs(mean_score) * mean_scale + mean_score * mean_score;
  *moments_resolved = variance_score > 0 &&
    variance_scale <= maximum_cancellation * variance_score &&
    mean_scale * mean_scale <=
      maximum_cancellation * maximum_cancellation * variance_score;
  *centered_mean     = sd * mean_score;
  *centered_variance = sd * sd * variance_score;
  return true;
}

}  // namespace

void cpp_selnorm_kernel_predictive_summary(
  double q,
  double mean,
  double sd,
  double sei,
  const double *omega,
  double alpha,
  int phack_kind,
  int kernel_mode,
  const SelNormKernelData &data,
  double *log_lower,
  double *log_upper,
  double *moment_mean,
  double *moment_variance,
  int omega_stride)
{
  const double nan = std::numeric_limits<double>::quiet_NaN();
  if (kernel_mode == SELKERNEL_STEP && data.trusted_step_partition &&
      sd > 0 && std::isfinite(sd) && sei > 0 && std::isfinite(sei) &&
      std::isfinite(mean) && std::isfinite(q) &&
      (data.effect_sign == 1 || data.effect_sign == -1) &&
      valid_phack_kind(phack_kind) && valid_phack_kind(data.q)) {
    const double signed_mean = data.effect_sign * mean;
    const double q_score = stable_normal_score(
      data.effect_sign * q, signed_mean, sd
    );
    double signed_log_lower;
    double signed_log_upper;
    double centered_mean;
    double centered_variance;
    bool moments_resolved;
    // A cell whose shared moments are ill-conditioned has a narrow interval
    // carrying its mass, which conditions its tails as well; it uses the
    // separate kernels below for all four values.
    if (std::isfinite(q_score) &&
        step_predictive_summary_shared(
          omega, data, data.effect_sign * q, q_score, signed_mean, sd, sei, omega_stride,
          &signed_log_lower, &signed_log_upper,
          &centered_mean, &centered_variance, &moments_resolved
        ) && moments_resolved) {
      const double result_mean = data.effect_sign * (signed_mean + centered_mean);
      if (std::isfinite(result_mean) && std::isfinite(centered_variance) &&
          centered_variance >= 0) {
        *log_lower       = data.effect_sign == 1 ? signed_log_lower : signed_log_upper;
        *log_upper       = data.effect_sign == 1 ? signed_log_upper : signed_log_lower;
        *moment_mean     = result_mean;
        *moment_variance = centered_variance;
        return;
      }
    }
  }

  cpp_selnorm_kernel_log_tail_pair(
    q, mean, sd, sei, omega, alpha, phack_kind, kernel_mode, data,
    log_lower, log_upper, omega_stride, false
  );
  double moment_second = nan;
  cpp_selnorm_kernel_moments(
    mean, sd, sei, omega, alpha, phack_kind, kernel_mode, data,
    moment_mean, &moment_second, omega_stride, false, moment_variance
  );
}

double cpp_selnorm_kernel_threshold(
  double z_threshold,
  double mean,
  double sd,
  double sei,
  const double *omega,
  double alpha,
  int phack_kind,
  int kernel_mode,
  const SelNormKernelData &data,
  double *inverse_weight,
  int omega_stride,
  bool validate_omega)
{
  *inverse_weight = std::numeric_limits<double>::quiet_NaN();

  if (!(z_threshold >= 0) || !(sd > 0) || !(sei > 0) ||
      !valid_kernel_mode(kernel_mode) ||
      !(data.effect_sign == 1 || data.effect_sign == -1) ||
      !valid_phack_kind(phack_kind) ||
      !valid_phack_kind(data.q)) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  const double upper_score = stable_affine_score(
    z_threshold, sei, mean, sd
  );
  const double lower_score = stable_affine_score(
    -z_threshold, sei, mean, sd
  );

  if (kernel_mode == SELKERNEL_NORMAL) {
    *inverse_weight = 1;
    return pnorm(upper_score, 0, 1, false, false) +
      pnorm(lower_score, 0, 1, true, false);
  }

  const bool use_phack = (kernel_mode == SELKERNEL_PHACK_POWER ||
    kernel_mode == SELKERNEL_STEP_PHACK_POWER) && phack_kind > 0 && alpha > 0;
  if (use_phack) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (kernel_mode == SELKERNEL_PHACK_POWER) {
    *inverse_weight = 1;
    return pnorm(upper_score, 0, 1, false, false) +
      pnorm(lower_score, 0, 1, true, false);
  }

  if (validate_omega && !validate_omega_values(omega, data, omega_stride)) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  // Every continuous selected-normal response has |Z| > 0 almost surely.
  // Evaluate this boundary directly instead of summing rounded tail masses.
  if (z_threshold == 0.0) {
    const double log_norm = cpp_selnorm_kernel_log_norm(
      mean, sd, sei, omega, alpha, phack_kind, kernel_mode, data,
      omega_stride, false);
    if (!std::isfinite(log_norm)) return std::numeric_limits<double>::quiet_NaN();
    *inverse_weight = std::exp(-log_norm);
    return 1.0;
  }

  const double signed_mean = data.effect_sign * mean;

  // A near-unit selected tail probability is determined by its central
  // complement. Retain the exact normalizer used by the successful tail pair.
  const auto finish_probability = [&](double upper_prob, double lower_prob,
                                      double log_normalizer) {
    const double tails = upper_prob + lower_prob;
    if (!std::isfinite(tails) || tails < 0.0 || !std::isfinite(log_normalizer)) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    if (tails <= .5) return tails;
    const double central_lower = stable_affine_score(-z_threshold, sei, signed_mean, sd);
    const double central_upper = stable_affine_score(z_threshold, sei, signed_mean, sd);
    const double log_central = step_log_normalizer_score_space(
      omega, data, signed_mean, sd, sei, omega_stride, central_lower, central_upper);
    if (log_central == -INFINITY) return 1.0;
    if (!std::isfinite(log_central) || log_central > log_normalizer) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    const double probability = -std::expm1(log_central - log_normalizer);
    return std::isfinite(probability) && probability >= 0.0 && probability <= 1.0 ?
      probability : std::numeric_limits<double>::quiet_NaN();
  };

  if (data.trusted_step_partition && data.telescope_probabilities) {
    double upper_prob;
    double lower_prob;
    double log_normalizer;
    const double q_upper_z = data.effect_sign * z_threshold;
    const double q_lower_z = -q_upper_z;
    const bool upper_signed_lower_tail = data.effect_sign == 1 ? false : true;
    const bool lower_signed_lower_tail = data.effect_sign == 1 ? true : false;

    if (step_cdf_pair_trusted_telescoping(
          omega, data,
          q_upper_z, upper_signed_lower_tail,
          q_lower_z, lower_signed_lower_tail,
          signed_mean, sd, sei, omega_stride,
          &upper_prob, &lower_prob, inverse_weight, &log_normalizer
        )) {
      return finish_probability(upper_prob, lower_prob, log_normalizer);
    }
  }

  double upper_prob;
  double lower_prob;
  double log_normalizer;
  if (step_cdf_pair_logspace(
        omega, data,
        data.effect_sign * z_threshold,
        data.effect_sign == 1 ? false : true,
        -data.effect_sign * z_threshold,
        data.effect_sign == 1 ? true : false,
        signed_mean, sd, sei, omega_stride, data.trusted_step_partition,
        &upper_prob, &lower_prob, inverse_weight, &log_normalizer
      )) {
    return finish_probability(upper_prob, lower_prob, log_normalizer);
  }

  return std::numeric_limits<double>::quiet_NaN();
}

double cpp_selnorm_kernel_rng(
  double mean,
  double sd,
  double sei,
  const double *omega,
  double u_bin,
  double u_interval,
  double alpha,
  int phack_kind,
  int kernel_mode,
  const SelNormKernelData &data,
  int omega_stride,
  bool validate_omega)
{
  std::vector<double> mass(static_cast<std::size_t>(data.n_bins));
  std::vector<double> lower(static_cast<std::size_t>(data.n_bins));
  std::vector<double> upper(static_cast<std::size_t>(data.n_bins));

  return cpp_selnorm_kernel_rng_workspace(
    mean, sd, sei, omega, u_bin, u_interval, alpha, phack_kind,
    kernel_mode, data, mass.data(), lower.data(), upper.data(),
    omega_stride, validate_omega
  );
}

double cpp_selnorm_kernel_rng_workspace(
  double mean,
  double sd,
  double sei,
  const double *omega,
  double u_bin,
  double u_interval,
  double alpha,
  int phack_kind,
  int kernel_mode,
  const SelNormKernelData &data,
  double *mass,
  double *lower,
  double *upper,
  int omega_stride,
  bool validate_omega)
{
  if (!(sd > 0) || !(sei > 0) ||
      !(u_bin >= 0) || !(u_bin <= 1) ||
      !(u_interval >= 0) || !(u_interval <= 1) ||
      !valid_kernel_mode(kernel_mode) ||
      !(data.effect_sign == 1 || data.effect_sign == -1) ||
      !valid_phack_kind(phack_kind) ||
      !valid_phack_kind(data.q)) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  if (kernel_mode == SELKERNEL_NORMAL) {
    return qnorm(u_interval, mean, sd, true, false);
  }

  const bool use_phack = (kernel_mode == SELKERNEL_PHACK_POWER ||
    kernel_mode == SELKERNEL_STEP_PHACK_POWER) && phack_kind > 0 && alpha > 0;
  if (use_phack) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (kernel_mode == SELKERNEL_PHACK_POWER) {
    return qnorm(u_interval, mean, sd, true, false);
  }

  if (validate_omega && !validate_omega_values(omega, data, omega_stride)) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  const double signed_mean = data.effect_sign * mean;

  if (data.trusted_step_partition && data.telescope_probabilities) {
    bool ok = false;
    const double score = step_rng_trusted_partition(
      omega, data, signed_mean, sd, sei, u_bin, u_interval,
      omega_stride, mass, lower, upper, NULL, &ok
    );
    if (ok) {
      return selnorm_fma(data.effect_sign * score, sd, mean);
    }
  }

  const double score = step_rng_logspace(
    omega, data, signed_mean, sd, sei, u_bin, u_interval, omega_stride,
    data.trusted_step_partition, mass, lower, upper
  );

  return selnorm_fma(data.effect_sign * score, sd, mean);
}

bool cpp_selnorm_step_rng_prepare_partition(
  double mean, double sd, double sei, const double *omega,
  const SelNormKernelData &data, double *mass, double *lower, double *upper,
  int *n_groups, double *normalizer, double *log_normalizer)
{
  if (!(sd > 0) || !(sei > 0) || !std::isfinite(mean) ||
      !std::isfinite(sd) || !std::isfinite(sei) ||
      !(data.effect_sign == 1 || data.effect_sign == -1) ||
      !data.trusted_step_partition || !data.telescope_probabilities) {
    return false;
  }
  bool ok = false;
  *normalizer = step_normalizer_trusted_partition(
    omega, data, data.effect_sign * mean, sd, sei, 1,
    mass, lower, upper, n_groups, &ok
  );
  if (!ok) return false;
  *log_normalizer = std::log(*normalizer);
  return std::isfinite(*log_normalizer);
}

double cpp_selnorm_step_rng_from_partition(
  double mean, double sd, int effect_sign, double u_bin, double u_interval,
  const double *mass, const double *lower, const double *upper,
  int n_groups, double normalizer)
{
  if (!(u_bin >= 0) || !(u_bin <= 1) ||
      !(u_interval >= 0) || !(u_interval <= 1)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  const double score = step_rng_prepared_partition(
    u_bin, u_interval, mass, lower, upper, n_groups, normalizer
  );
  return selnorm_fma(effect_sign * score, sd, mean);
}

double cpp_selnorm_step_log_norm_rng_workspace(
  double mean,
  double sd,
  double sei,
  const double *omega,
  double u_bin,
  double u_interval,
  const SelNormKernelData &data,
  double *mass,
  double *lower,
  double *upper,
  double *log_normalizer,
  int omega_stride,
  bool validate_omega)
{
  if (!(sd > 0) || !(sei > 0) || !std::isfinite(mean) ||
      !std::isfinite(sd) || !std::isfinite(sei) ||
      !(u_bin >= 0) || !(u_bin <= 1) ||
      !(u_interval >= 0) || !(u_interval <= 1) ||
      !(data.effect_sign == 1 || data.effect_sign == -1) ||
      !data.trusted_step_partition || !data.telescope_probabilities ||
      (validate_omega &&
       !validate_omega_values(omega, data, omega_stride))) {
    *log_normalizer = std::numeric_limits<double>::quiet_NaN();
    return std::numeric_limits<double>::quiet_NaN();
  }

  *log_normalizer = std::numeric_limits<double>::quiet_NaN();
  const double signed_mean = data.effect_sign * mean;
  bool ok = false;
  const double score = step_rng_trusted_partition(
    omega, data, signed_mean, sd, sei, u_bin, u_interval,
    omega_stride, mass, lower, upper, log_normalizer, &ok
  );
  if (ok && std::isfinite(*log_normalizer)) {
    return selnorm_fma(data.effect_sign * score, sd, mean);
  }

  *log_normalizer = step_log_normalizer_score_space(
    omega, data, signed_mean, sd, sei, omega_stride
  );
  const double fallback_score = step_rng_logspace(
    omega, data, signed_mean, sd, sei, u_bin, u_interval, omega_stride,
    true, mass, lower, upper
  );
  return selnorm_fma(data.effect_sign * fallback_score, sd, mean);
}


// ---------------------------------------------------------------------------
// The zplot star path's step normalizers (SelNormStarNormalizerRow, selnorm.h)
// ---------------------------------------------------------------------------

// selnorm_cdf_table::evaluate with each Horner product rounded on its own, as
// the star lanes evaluate the table (selnorm-star-normalizer.cc.inc).
static inline bool cdf_table_value_separate(double score, double *output)
{
  namespace table = selnorm_cdf_table;
  if (!std::isfinite(score) || score <= table::left || score >= table::right) return false;
  const double position = (score - table::left) / table::step;
  int index = static_cast<int>(position);
  // index * step is exact, so each edge is one rounded sum.
  if (score < table::left + index * table::step) --index;
  else if (score >= table::left + (index + 1) * table::step) ++index;
  if (index < 0 || index >= table::cells) return false;
  const double u = (score - (table::left + index * table::step)) / table::step;
  if (!(u >= 0 && u <= 1)) return false;
  double value = table::coefficient[index][5];
  for (int i = 4; i >= 0; --i) {
    value = selnorm_tail::separate_rounding(value * u) + table::coefficient[index][i];
  }
  if (!std::isfinite(value) || !(value > 0 && value < 1)) return false;
  *output = value;
  return true;
}

// One changed boundary of the telescoped batch in the scalar lane's form,
// which is step_normalizer_batch_telescoping's expression (a product used by
// the normalizer sum and, through its absolute value, by the magnitude); kept
// out of line so that the probe below evaluates it as compiled code.
#if defined(__GNUC__)
__attribute__((noinline))
#endif
double star_normalizer_step_probe(double step, double tail, double normalizer, double *magnitude)
{
  selnorm_star_lanes::Scalar::telescope(step, tail, normalizer, *magnitude, false);
  return normalizer;
}

// Whether this build contracts that normalizer sum into a fused multiply-add.
// The operands pass through volatile objects, so the compiler cannot evaluate
// the call itself: (1 + 2^-30)^2 = 1 + 2^-29 + 2^-60 rounds to 1 + 2^-29, so
// the separately rounded sum is 0 and the fused one 2^-60. The first call
// decides, once and thread-safely (a function-local static).
bool star_normalizer_step_fused()
{
  static const bool fused = [] {
    volatile double step = 1.0 + 0x1p-30, tail = 1.0 + 0x1p-30, normalizer = -(1.0 + 0x1p-29);
    double magnitude = 0.0;
    return star_normalizer_step_probe(step, tail, normalizer, &magnitude) != 0.0;
  }();
  return fused;
}

// The shared bodies, once per lane.
namespace star_normalizer_scalar {
#define SELNORM_STAR_LANE selnorm_star_lanes::Scalar
#define SELNORM_STAR_TARGET
#include "selnorm-star-normalizer.cc.inc"
#undef SELNORM_STAR_TARGET
#undef SELNORM_STAR_LANE
}
#if SELNORM_STAR_HAS_X86
namespace star_normalizer_avx2 {
#define SELNORM_STAR_LANE selnorm_star_lanes::Avx2
#define SELNORM_STAR_TARGET SELNORM_STAR_AVX2_TARGET
#include "selnorm-star-normalizer.cc.inc"
#undef SELNORM_STAR_TARGET
#undef SELNORM_STAR_LANE
}
#endif
#if SELNORM_STAR_HAS_AVX512
namespace star_normalizer_avx512 {
#define SELNORM_STAR_LANE selnorm_star_lanes::Avx512
#define SELNORM_STAR_TARGET SELNORM_STAR_AVX512_TARGET
#include "selnorm-star-normalizer.cc.inc"
#undef SELNORM_STAR_TARGET
#undef SELNORM_STAR_LANE
}
#endif
#if SELNORM_STAR_HAS_NEON
namespace star_normalizer_neon {
#define SELNORM_STAR_LANE selnorm_star_lanes::Neon
#define SELNORM_STAR_TARGET SELNORM_STAR_NEON_TARGET
#include "selnorm-star-normalizer.cc.inc"
#undef SELNORM_STAR_TARGET
#undef SELNORM_STAR_LANE
}
#endif

// The routing of step_normalizer_product for every batch of one row, and the
// constants it derives from the row's sd and sei, the weights and the
// partition (step_normalizer_batch_telescoping for the telescoped batch).
bool cpp_selnorm_star_normalizer_row(double sd, double sei, const double *omega,
  const SelNormKernelData &data, int lane, SelNormStarNormalizerRow *row)
{
  *row = SelNormStarNormalizerRow();
  row->lane = lane;
  row->sd = sd;
  row->sei = sei;
  row->omega = omega;
  row->data = &data;
  row->effect_sign = data.effect_sign;
  if (!(sd > 0) || !std::isfinite(sd) || !(sei > 0) || !std::isfinite(sei) ||
      !data.trusted_step_partition || !data.telescope_probabilities || data.n_bins < 1 ||
      !(data.effect_sign == 1 || data.effect_sign == -1)) {
    return false;
  }
  if (data.bounded_cdf && data.n_bins == 2 && std::isfinite(data.z_lower[0]) && std::isfinite(omega[1])) {
    const bool bounded = omega[0] >= std::numeric_limits<double>::min() &&
      omega[1] >= std::numeric_limits<double>::min() && std::isfinite(omega[0]) && std::isfinite(omega[1]);
    row->route = SelNormStarRoute::bounded;
    row->bounded = bounded;
    row->cutoff = data.z_lower[0];
    row->last = bounded ? std::min(omega[0], omega[1]) : omega[1];
    row->difference = bounded ? std::max(omega[0], omega[1]) - row->last : omega[0] - row->last;
    row->direction = bounded && omega[0] < omega[1] ? -1.0 : 1.0;
    row->absolute_last = std::abs(row->last);
    // The original direct/log routing at the strict normal-minimum floor.
    row->bounded_tail = bounded && row->last > std::numeric_limits<double>::min();
    return true;
  }
  // A telescoped batch the batch form always declines goes to the per-node form.
  row->route = SelNormStarRoute::per_node;
  row->fused_step = star_normalizer_step_fused();
  row->last = omega[data.n_bins - 1];
  if (!std::isfinite(row->last)) return true;
  row->inverse_sd = data.effect_sign / sd;
  if (!std::isfinite(row->inverse_sd) || data.n_bins - 1 > SELNORM_TAIL_MAX_BINS) return true;
  int boundaries = 0;
  for (int bin = 0; bin < data.n_bins - 1; ++bin) {
    const double step = omega[bin] - omega[bin + 1];
    if (!std::isfinite(step)) return true;
    if (step == 0.0) continue;
    const double scaled = data.z_lower[bin] * sei / sd;
    if (!std::isfinite(scaled)) return true;
    row->offset[boundaries] = scaled;
    row->step[boundaries] = step;
    ++boundaries;
  }
  row->boundaries = boundaries;
  row->route = SelNormStarRoute::telescoped;
  row->screen = lane != 0 && !selnorm_tail::older_tail_vector();
  return true;
}

// One bounded two-bin node in the scalar form of step_normalizer_product, for
// a node the batch bodies leave (a non-finite location or score).
static bool star_bounded_node(const SelNormStarNormalizerRow &row, const double *nodes, double base,
  double loading, std::size_t i, double inverse_scale, double *location, double *scaled, double *product)
{
  const double mean = nodes != nullptr ? base + loading * (nodes[i] + 0.0) : location[i];
  if (nodes != nullptr) location[i] = mean;
  if (!std::isfinite(mean)) return false;
  const double score = stable_affine_score(row.cutoff, row.sei, row.effect_sign * mean, row.sd);
  double probability;
  if (row.bounded_tail && std::isfinite(score) && std::abs(score) >= 8.0) {
    probability = row.direction * score > 0.0 ? 0.0 : 1.0;
  } else if (!row.bounded || !cdf_table_value_separate(-row.direction * score, &probability)) {
    probability = 0.5 * std::erfc(row.direction * score * M_SQRT1_2);
  }
  const double contribution = selnorm_tail::separate_rounding(row.difference * probability);
  const double normalizer = row.last + contribution;
  if (!std::isfinite(normalizer) ||
      !(normalizer > std::numeric_limits<double>::min()) ||
      !(normalizer > 1e-8 * (row.absolute_last + std::abs(contribution)))) {
    return false;
  }
  const double value = normalizer * inverse_scale;
  scaled[i] = value;
  if (product != nullptr) product[i] *= value;
  return true;
}

// The per-node telescoped form of one batch, at its (finite) locations.
static bool star_per_node(const SelNormStarNormalizerRow &row, const double *location, std::size_t count,
  double inverse_scale, double *scaled)
{
  for (std::size_t i = 0; i < count; ++i) {
    if (!std::isfinite(location[i])) return false;
    double omega_last = 0.0, normalizer = 0.0;
    if (!step_normalizer_trusted_telescoping(row.omega, *row.data, row.effect_sign * location[i], row.sd,
        row.sei, 1, nullptr, nullptr, &omega_last, &normalizer)) {
      return false;
    }
    scaled[i] = normalizer * inverse_scale;
  }
  return true;
}

bool cpp_selnorm_star_normalizers(const SelNormStarNormalizerRow &row, const double *nodes,
  double base, double loading, bool fused, std::size_t count, double inverse_scale,
  double *location, double *scaled, double *product, SelNormStarNormalizerTrace *trace)
{
  unsigned *executed = trace != nullptr ? &trace->lanes : nullptr;
  if (row.route == SelNormStarRoute::bounded) {
    // Vector packs until one has a non-finite location or score; the scalar
    // body from there, with the scalar form for each node it leaves.
    // Vector packs need bounded weights (the table); the scalar body serves the rest.
    int lane = row.bounded ? row.lane : 0;
    std::size_t at = 0;
    while (at < count) {
      bool failed = false;
      std::size_t done;
#if SELNORM_STAR_HAS_AVX512
      if (lane == 2) {
        done = star_normalizer_avx512::bounded_batch(row, nodes, base, loading, fused, at, count, inverse_scale,
          location, scaled, product, &failed, executed);
      } else
#endif
#if SELNORM_STAR_HAS_X86
      if (lane == 1) {
        done = star_normalizer_avx2::bounded_batch(row, nodes, base, loading, fused, at, count, inverse_scale,
          location, scaled, product, &failed, executed);
      } else
#elif SELNORM_STAR_HAS_NEON
      if (lane == 3) {
        done = star_normalizer_neon::bounded_batch(row, nodes, base, loading, fused, at, count, inverse_scale,
          location, scaled, product, &failed, executed);
      } else
#endif
      {
        done = star_normalizer_scalar::bounded_batch(row, nodes, base, loading, fused, at, count, inverse_scale,
          location, scaled, product, &failed, executed);
      }
      if (failed) return false;
      if (done >= count) return true;
      if (lane != 0) {
        lane = 0;
        at = done;
        continue;
      }
      if (!star_bounded_node(row, nodes, base, loading, done, inverse_scale, location, scaled, product)) return false;
      at = done + 1;
    }
    return true;
  }
  if (row.route != SelNormStarRoute::telescoped && row.route != SelNormStarRoute::per_node) return false;
  int state = 0;
  if (row.route == SelNormStarRoute::telescoped) {
    // The original routine's check is 1e-8 of the magnitude. A screened vector
    // lane (row.screen: its tails differ from that routine's in the last bits)
    // keeps only batches above 2^-10 of it: there the cancellation amplifies
    // the tails' difference at most 2^10 times, far from the 1e-8 limit in
    // both, so the decision is the original routine's (unless a value lies
    // within that amplified difference of the smallest normal or of overflow).
    // The scalar body evaluates every other batch from the stored locations,
    // with the original routine's values and decision bit for bit.
    const double ratio = row.screen ? 0x1p-10 : 1e-8;
#if SELNORM_STAR_HAS_AVX512
    if (row.lane == 2) {
      state = star_normalizer_avx512::telescoped_batch(row, nodes, base, loading, fused, count, inverse_scale,
        location, scaled, ratio, executed);
    } else
#endif
#if SELNORM_STAR_HAS_X86
    if (row.lane == 1) {
      state = star_normalizer_avx2::telescoped_batch(row, nodes, base, loading, fused, count, inverse_scale,
        location, scaled, ratio, executed);
    } else
#elif SELNORM_STAR_HAS_NEON
    if (row.lane == 3) {
      state = star_normalizer_neon::telescoped_batch(row, nodes, base, loading, fused, count, inverse_scale,
        location, scaled, ratio, executed);
    } else
#endif
    {
      state = star_normalizer_scalar::telescoped_batch(row, nodes, base, loading, fused, count, inverse_scale,
        location, scaled, ratio, executed);
    }
    if (state == 0 && row.screen) {
      state = star_normalizer_scalar::telescoped_batch(row, nullptr, 0.0, 0.0, fused, count, inverse_scale,
        location, scaled, 1e-8, executed);
    }
    if (state < 0) return false;
    if (trace != nullptr) trace->telescoped = state;
  } else if (nodes != nullptr) {
    for (std::size_t i = 0; i < count; ++i) location[i] = base + loading * (nodes[i] + 0.0);
  }
  // A batch the telescoped form declines moves to the per-node form.
  if (state == 0 && !star_per_node(row, location, count, inverse_scale, scaled)) return false;
  if (product != nullptr) {
    for (std::size_t i = 0; i < count; ++i) product[i] *= scaled[i];
  }
  return true;
}
