#ifndef SELNORM_H_
#define SELNORM_H_

#include <cstddef>
#include <vector>
#include "selnorm-fma.h"
#include "selnorm-node-product.h"

// Longest step partition the batched tail kernel hoists cutoffs for; longer
// partitions use the unchanged per-element evaluator.
#define SELNORM_TAIL_MAX_BINS 64

// Largest certified factor rank the deterministic factor routes accept. The
// affordable quadrature at a given rank is decided by the node budget and the
// runtime support shape, not by this cap; the cap bounds the workspaces the
// kernels and the JAGS distributions allocate per block.
#define SELNORM_FACTOR_MAX_RANK 8

// Node budget one deterministic factor rule may spend. A tensor rule costs
// `order^rank` and the nested forest rule `order^(depth + 1)`; both are capped
// here. The value reproduces the per-rank rule counts the ladder used to carry
// as constants: `63^3` and `21^4` are the largest rules the rank three and
// rank four sequences reached, and the next rung of either exceeds it.
#define SELNORM_FACTOR_NODE_BUDGET 262144.0

// Whether one rule of this order fits the budget at the given cost exponent.
inline bool selnorm_factor_rule_affordable(int order, int exponent)
{
  double nodes = 1.0;
  for (int axis = 0; axis < exponent; ++axis) {
    nodes *= static_cast<double>(order);
    if (nodes > SELNORM_FACTOR_NODE_BUDGET) return false;
  }
  return true;
}

enum SelKernelMode {
  SELKERNEL_NORMAL           = 0,
  SELKERNEL_STEP             = 1,
  SELKERNEL_PHACK_POWER      = 2,
  SELKERNEL_STEP_PHACK_POWER = 3
};

enum SelVectorRule {
  SELVECTOR_PRODUCT = 0,
  SELVECTOR_BEST_ONE_SIDED = 1,
  SELVECTOR_BEST_TWO_SIDED = 2
};

double cpp_selnorm_normal_interval_log_prob(
  double lower, double upper, double mean, double sd
);

double cpp_selnorm_normal_interval_quantile(
  double lower, double upper, double mean, double sd, double u
);

struct SelNormKernelData {
  int n_bins;
  int n_segments;
  int effect_sign;
  int q;
  const double *z_lower;
  const double *z_upper;
  const double *phack_z_source;
  const double *phack_z_dest;
  const double *segment_bounds;
  const int *segment_step_bin;
  const int *segment_phack_region;
  const double *segment_step_bin_real;
  const double *segment_phack_region_real;
  bool trusted_step_partition;
  bool telescope_probabilities;
  // Set only on a call-owned R post-fit integration copy.
  bool bounded_cdf = false;
};

// Whether a finite cutoff separates two different adjacent step weights. A
// block without such a transition has a constant selection weight over the
// actual axes, so its quadrature has no aliasing to certify.
bool cpp_selnorm_step_has_transitions(
  const double *omega, const SelNormKernelData &data, int omega_stride = 1
);

// Additional finite-rule selection-transition heuristic. The actual axes are
// standard Gaussian; loading is column-major dimension by rank. Existing error
// and exterior-mass gates remain separate. This is not a global error bound.
// `width_scale` multiplies every step width (residual SD over |loading|) the
// rule compares with a node gap; the default 1 is the rule itself, a larger
// scale relaxes it (the product-rule certificate asks for edges no narrower
// than a fixed fraction of the gap, see selnorm-mv.cc).
// Optional `axis_width_scales` replaces the scalar scale separately per axis.
bool cpp_selnorm_step_rule_resolves_transitions(
  const double *nodes, int offset, int order,
  const double *mean, const double *residual_sd, const double *loading,
  int dimension, int rank, const double *selection_se,
  const double *omega, const SelNormKernelData &data, int omega_stride = 1,
  double width_scale = 1.0, const double *axis_width_scales = nullptr
);

double cpp_selnorm_bounded_cdf_absolute_error();

bool selnorm_is_descending_step_partition(const double *z_lower,
                                          const double *z_upper,
                                          int n_bins);

double cpp_selnorm_normal_lpdf(double x, double mean, double sd);

double cpp_selnorm_affine_normal_lpdf_log_scale(
  double z, double sei, double mean, double sd, double log_scale
);

double cpp_selnorm_affine_normal_pdf_log_scale(
  double z, double sei, double mean, double sd, double log_scale
);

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
  int omega_stride = 1,
  bool validate_omega = true
);

double cpp_selnorm_kernel_log_norm(
  double mean,
  double sd,
  double sei,
  const double *omega,
  double alpha,
  int phack_kind,
  int kernel_mode,
  const SelNormKernelData &data,
  int omega_stride = 1,
  bool validate_omega = true
);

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
  int omega_stride = 1,
  bool lower_tail = true,
  bool validate_omega = true
);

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
  int omega_stride = 1,
  bool validate_omega = true
);

double cpp_selnorm_step_log_norm(
  double mean,
  double sd,
  double sei,
  const double *omega,
  const SelNormKernelData &data,
  int omega_stride = 1,
  bool validate_omega = true
);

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
  int omega_stride = 1,
  bool validate_omega = true
);

// Multiply one row's normalizers over a quadrature grid. The caller validates
// omega once per likelihood state; false retains the scalar/log-scale fallback.
bool cpp_selnorm_step_normalizer_product(
  const double *mean, std::size_t count, double sd, double sei,
  const double *omega, const SelNormKernelData &data, long double *product
);
#if !SELNORM_LONG_DOUBLE_HAS_RANGE
bool cpp_selnorm_step_normalizer_product(
  const double *mean, std::size_t count, double sd, double sei,
  const double *omega, const SelNormKernelData &data, SelNormScaledProduct *product
);
#endif

// The step normalizers of one row of the zplot star path, in the routing,
// values and failure conditions of cpp_selnorm_step_normalizer_product for
// the same batch (bounded two-bin table, telescoped batch, per-node telescoped
// form), without a product range check. cpp_selnorm_star_normalizer_row
// decides the route and its constants once for a row (its sd and sei, the
// weights and the partition; false when no batch can have a direct value);
// cpp_selnorm_star_normalizers then evaluates one batch: the child locations
// base + loading * (nodes[i] + 0.0) (written to `location`; with `nodes` NULL
// the locations are read from it), each normalizer times `inverse_scale` into
// `scaled`, and that value multiplied into `product` when it is not NULL. A
// failing telescoped batch moves only itself to the per-node form; false means
// no direct value for some location. `fused` tells the vector lanes whether
// the build contracts the location expression, and `fused_step` whether it
// contracts the telescoped batch's normalizer sum (star_normalizer_step_fused);
// `lane` is selnorm_tail::star_lane(). A `trace`, when given, records what the
// batch did (for the tests).
enum class SelNormStarRoute {
  none,        // no batch of the row has a direct value
  bounded,     // the bounded two-bin table (vector packs need `bounded` weights)
  telescoped,  // the telescoped batch, a failing batch moving to the per-node form
  per_node     // the per-node telescoped form for every batch
};
struct SelNormStarNormalizerRow {
  SelNormStarRoute route = SelNormStarRoute::none;
  int lane = 0;
  bool bounded = false, bounded_tail = false, fused_step = false;
  // A vector lane whose tails are not the original batch routine's (builds
  // whose older tail helpers have no vector lane: clang, AArch64) keeps a
  // telescoped batch only when every value exceeds 2^-10 of its magnitude; the
  // scalar body, which is that routine, evaluates every other batch.
  bool screen = false;
  int effect_sign = 1, boundaries = 0;
  double sd = 0, sei = 0, cutoff = 0, last = 0, difference = 0, direction = 1, absolute_last = 0;
  double inverse_sd = 0;
  double offset[SELNORM_TAIL_MAX_BINS] = {}, step[SELNORM_TAIL_MAX_BINS] = {};
  const double *omega = nullptr;
  const SelNormKernelData *data = nullptr;
};
struct SelNormStarNormalizerTrace {
  // 1 when the telescoped batch form accepted the batch, 0 when it moved it to
  // the per-node form, -1 when the row has another route.
  int telescoped = -1;
  // Bit 1 << id set by each lane body that ran (selnorm_star_lanes::*::id).
  unsigned lanes = 0;
};
bool cpp_selnorm_star_normalizer_row(double sd, double sei, const double *omega,
  const SelNormKernelData &data, int lane, SelNormStarNormalizerRow *row);
bool cpp_selnorm_star_normalizers(const SelNormStarNormalizerRow &row, const double *nodes,
  double base, double loading, bool fused, std::size_t count, double inverse_scale,
  double *location, double *scaled, double *product, SelNormStarNormalizerTrace *trace = nullptr);
// Whether this build contracts the telescoped batch's normalizer sum, decided
// once by an out-of-line probe of the scalar lane's expression.
bool star_normalizer_step_fused();
// step_normalizer_batch_telescoping on one batch, for the tests: its values
// (without a product) in `normalizer`, its tails in the scalar lane when
// `scalar_tail` is set and in the CPU's vector lane otherwise; false when it
// declines the batch.
bool cpp_selnorm_step_normalizer_batch(const double *mean, std::size_t count, double sd, double sei,
  const double *omega, const SelNormKernelData &data, bool scalar_tail, double *normalizer);

// Double-precision node products for the product ladders: the arithmetic of the
// batch routine behind cpp_selnorm_step_normalizer_product with the node
// products in double. The constants of the rows that do not depend on the node
// are built once per kernel call and shared by every rung and shifted copy of
// that call. A plan belongs to one call (the batch entries are threaded) and is
// never shared. It is not usable when `rows * log2(smallest positive omega)` is
// below -960, where the node products leave the double range for any row, or
// when a row's geometry is unsupported (the caller then keeps the full-range
// routine above).
class SelNormDoubleProducts {
 public:
  void build(const double *residual_sd, const double *selection_se, int rows,
             const double *omega, const SelNormKernelData &data);
  bool usable() const { return usable_; }
  // Multiply the normalizers of `row` at the `count` locations in `mean` into
  // `product`. The normalizers of the whole row are computed into the
  // caller-owned `normalizer` (at least `count` doubles) and checked as the
  // batch routine does before the first product is multiplied; every updated
  // node product must lie in [2^-960, 2^960]. False means "out of range": the
  // products are untouched after a failed check and partly updated after a
  // product out of range, and the caller discards every product of the rung
  // and evaluates it with the full-range routine.
  bool multiply(int row, const double *mean, std::size_t count, double *product,
                double *normalizer) const;

 private:
  bool usable_ = false;
  // The changed boundaries and their weight differences belong to the selection
  // weights alone. Per row, `row_stride_` doubles hold the inverse residual SD
  // and then one scaled cutoff per changed boundary.
  int boundaries_ = 0;
  int row_stride_ = 0;
  double last_ = 0.0;
  double difference_[SELNORM_TAIL_MAX_BINS];
  std::vector<double> rows_;
};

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
  bool lower_tail = true
);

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
  const double *omega, int omega_stride
);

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
  int omega_stride = 1,
  bool validate_omega = true
);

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
  int omega_stride = 1,
  bool validate_omega = true,
  double *moment_variance = nullptr
);

// Paired log tails at q and the mean and variance of one selected-normal cell:
// the values of cpp_selnorm_kernel_log_tail_pair() and
// cpp_selnorm_kernel_moments() with a variance. Step cells over a trusted
// partition evaluate each boundary once for all four; other cells, and cells
// with a tail mass near underflow, with weights large enough that a bin
// probability lost to underflow could matter, or whose shared moments would
// lose more than four digits to cancellation, use those two kernels. The
// moment kernel shifts and scales rare bins before integrating their moments.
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
  int omega_stride = 1
);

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
  int omega_stride = 1,
  bool validate_omega = true
);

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
  int omega_stride = 1,
  bool validate_omega = true
);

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
  int omega_stride = 1,
  bool validate_omega = true
);

bool cpp_selnorm_step_rng_prepare_partition(
  double mean, double sd, double sei, const double *omega,
  const SelNormKernelData &data, double *mass, double *lower, double *upper,
  int *n_groups, double *normalizer, double *log_normalizer
);

double cpp_selnorm_step_rng_from_partition(
  double mean, double sd, int effect_sign, double u_bin, double u_interval,
  const double *mass, const double *lower, const double *upper,
  int n_groups, double normalizer
);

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
  int omega_stride = 1,
  bool validate_omega = true
);

#endif
