// Shared bodies of the zplot star path's step normalizers, instantiated per
// lane from selnorm-api.cc.inc (see selnorm-star-kernel.cc.inc for the form:
// SELNORM_STAR_LANE names the lane operations of selnorm-star-lanes.h and
// SELNORM_STAR_TARGET their target attribute). One call handles one batch of
// a row: the child locations of one common node (or a singleton's nodes), the
// unit in which the original path routes and retries its normalizers. The
// row's routing and constants come from cpp_selnorm_star_normalizer_row, so a
// batch only evaluates; each value is written already scaled, and the bounded
// route also multiplies it into the group product. Each body sets its lane's
// bit (1 << Lane::id) in `executed` when that is given, for the tests.

typedef SELNORM_STAR_LANE Lane;

// The child locations of a pack: base + loading * (node + 0.0) when `nodes` is
// given, else the supplied locations.
SELNORM_STAR_TARGET SELNORM_TAIL_INLINE Lane::Value batch_location(const double *nodes, double base,
    double loading, bool fused, const double *location, std::size_t start, int lanes)
{
  if (nodes != nullptr) {
    return Lane::location(Lane::splat(base), Lane::splat(loading),
      Lane::load_partial(nodes + start, lanes, nodes[start]), fused);
  }
  return Lane::load_partial(location + start, lanes, location[start]);
}

// The bounded two-bin normalizers of nodes [start, count): the stable affine
// score, the |score| >= 8 step value, the CDF table interior with its cell
// index corrected by the cell edges, the separately rounded Horner steps, the
// ordinary tail elsewhere, the separately rounded contribution and the batch
// checks. Returns `count` when done, or the first node of a pack with a
// non-finite location or score, which the caller evaluates in the scalar form
// (stable_affine_score rescales there). A value failing its checks sets
// *failed: the call has no direct value.
SELNORM_STAR_TARGET std::size_t bounded_batch(const SelNormStarNormalizerRow &row, const double *nodes,
    double base, double loading, bool fused, std::size_t start, std::size_t count, double inverse_scale,
    double *location, double *scaled, double *product, bool *failed, unsigned *executed)
{
  if (executed != nullptr) *executed |= 1u << Lane::id;
  namespace table = selnorm_cdf_table;
  const Lane::Value zero = Lane::zero(), one = Lane::splat(1.0);
  const Lane::Value cutoff = Lane::splat(row.cutoff), sei = Lane::splat(row.sei), sd = Lane::splat(row.sd);
  const Lane::Value sign = Lane::splat(static_cast<double>(row.effect_sign));
  const Lane::Value direction = Lane::splat(row.direction), reverse = Lane::splat(-row.direction);
  const Lane::Value left = Lane::splat(table::left), right = Lane::splat(table::right);
  const Lane::Value step = Lane::splat(table::step), cells = Lane::splat(table::cells);
  // Only the cell index uses this reciprocal; the edge comparisons below
  // correct it to the exact cell, so it equals the quotient's index.
  const Lane::Value inverse_step = Lane::splat(1.0 / table::step);
  const Lane::Value difference = Lane::splat(row.difference), last = Lane::splat(row.last);
  const Lane::Value absolute_last = Lane::splat(row.absolute_last), ratio = Lane::splat(1e-8);
  const Lane::Value smallest = Lane::splat(std::numeric_limits<double>::min());
  const Lane::Value eight = Lane::splat(8.0), scale = Lane::splat(inverse_scale);
  for (std::size_t s = start; s < count; s += Lane::width) {
    const int lanes = count - s < static_cast<std::size_t>(Lane::width) ? static_cast<int>(count - s) : Lane::width;
    const Lane::Mask active = Lane::first(lanes);
    const Lane::Value mean = batch_location(nodes, base, loading, fused, location, s, lanes);
    const Lane::Value gap = Lane::fused_score(cutoff, sei, Lane::negate(Lane::multiply(sign, mean)));
    if (Lane::any(Lane::but_not(Lane::both(Lane::finite(mean), Lane::finite(gap)), active))) return s;
    if (nodes != nullptr) Lane::store_partial(location + s, lanes, mean);
    const Lane::Value score = Lane::divide(gap, sd);
    const Lane::Mask tail = row.bounded_tail ? Lane::greater_equal(Lane::absolute(score), eight) :
      Lane::constant(false);
    const Lane::Value oriented = Lane::multiply(direction, score);
    const Lane::Value step_probability = Lane::select(Lane::greater(oriented, zero), zero, one);
    Lane::Value probability = step_probability;
    if (Lane::any(Lane::but_not(tail, active))) {
      Lane::Mask inside = Lane::constant(false);
      Lane::Value result = zero;
      if (row.bounded) {
        const Lane::Value argument = Lane::multiply(reverse, score);
        inside = Lane::both(Lane::greater(argument, left), Lane::less(argument, right));
        Lane::Value index = Lane::truncate(Lane::select(inside,
          Lane::multiply(Lane::subtract(argument, left), inverse_step), zero));
        const Lane::Mask below = Lane::less(argument, Lane::add(left, Lane::multiply(index, step)));
        const Lane::Mask above = Lane::but_not(below, Lane::greater_equal(argument,
          Lane::add(left, Lane::multiply(Lane::add(index, one), step))));
        index = Lane::select(below, Lane::subtract(index, one), Lane::select(above, Lane::add(index, one), index));
        inside = Lane::both(inside, Lane::both(Lane::greater_equal(index, zero), Lane::less(index, cells)));
        index = Lane::select(inside, index, zero);
        const Lane::Value unit = Lane::divide(Lane::subtract(argument, Lane::add(left, Lane::multiply(index, step))),
          step);
        inside = Lane::both(inside, Lane::both(Lane::greater_equal(unit, zero), Lane::less_equal(unit, one)));
        Lane::Value coefficient[6];
        Lane::table(index, coefficient);
        result = coefficient[5];
        for (int degree = 4; degree >= 0; --degree) {
          result = Lane::add(Lane::separate(Lane::multiply(result, unit)), coefficient[degree]);
        }
        inside = Lane::both(inside, Lane::both(Lane::finite(result),
          Lane::both(Lane::greater(result, zero), Lane::less(result, one))));
      }
      // Q(direction * score) where neither the step value nor the table applies.
      Lane::Value ordinary = zero;
      if (Lane::any(Lane::but_not(Lane::either(inside, tail), active))) ordinary = Lane::ordinary_tail(oriented);
      probability = Lane::select(tail, step_probability, Lane::select(inside, result, ordinary));
    }
    const Lane::Value contribution = Lane::separate(Lane::multiply(difference, probability));
    const Lane::Value normalizer = Lane::add(last, contribution);
    const Lane::Value bound = Lane::multiply(ratio, Lane::add(absolute_last, Lane::absolute(contribution)));
    const Lane::Mask valid = Lane::both(Lane::finite(normalizer),
      Lane::both(Lane::greater(normalizer, smallest), Lane::greater(normalizer, bound)));
    if (Lane::any(Lane::but_not(valid, active))) {
      *failed = true;
      return s;
    }
    const Lane::Value value = Lane::multiply(normalizer, scale);
    Lane::store_partial(scaled + s, lanes, value);
    if (product != nullptr) {
      Lane::store_partial(product + s, lanes, Lane::multiply(Lane::load_partial(product + s, lanes, 1.0), value));
    }
  }
  return count;
}

// The telescoped batch normalizers (step_normalizer_batch_telescoping): the
// last weight plus each changed boundary's weight difference times its upper
// tail, rounded as that routine's expression is in this build (Lane::telescope
// with row.fused_step), the contributions' magnitudes, and the batch checks
// (finite, above the smallest normal, above `ratio` times the magnitude: that
// routine's 1e-8, or the caller's stricter screen). Returns 1 when every value
// passes, 0 when some value fails (the caller then moves this batch to the
// per-node form, or to the scalar body) and -1 for a non-finite location (the
// call has no direct value). Values and locations are written either way.
SELNORM_STAR_TARGET int telescoped_batch(const SelNormStarNormalizerRow &row, const double *nodes,
    double base, double loading, bool fused, std::size_t count, double inverse_scale, double *location,
    double *scaled, double check_ratio, unsigned *executed)
{
  if (executed != nullptr) *executed |= 1u << Lane::id;
  const Lane::Value slope = Lane::splat(-row.inverse_sd), last = Lane::splat(row.last);
  const Lane::Value absolute_last = Lane::splat(std::fabs(row.last)), ratio = Lane::splat(check_ratio);
  const Lane::Value smallest = Lane::splat(std::numeric_limits<double>::min()), scale = Lane::splat(inverse_scale);
  bool passed = true;
  for (std::size_t s = 0; s < count; s += Lane::width) {
    const int lanes = count - s < static_cast<std::size_t>(Lane::width) ? static_cast<int>(count - s) : Lane::width;
    const Lane::Mask active = Lane::first(lanes);
    const Lane::Value mean = batch_location(nodes, base, loading, fused, location, s, lanes);
    if (Lane::any(Lane::but_not(Lane::finite(mean), active))) return -1;
    if (nodes != nullptr) Lane::store_partial(location + s, lanes, mean);
    Lane::Value normalizer = last, magnitude = absolute_last;
    for (int boundary = 0; boundary < row.boundaries; ++boundary) {
      const Lane::Value score = Lane::fused(mean, slope, Lane::splat(row.offset[boundary]));
      Lane::telescope(Lane::splat(row.step[boundary]), Lane::upper_tail(score), normalizer, magnitude,
        row.fused_step);
    }
    const Lane::Mask valid = Lane::both(Lane::finite(normalizer), Lane::both(Lane::greater(normalizer, smallest),
      Lane::greater(normalizer, Lane::multiply(ratio, magnitude))));
    if (Lane::any(Lane::but_not(valid, active))) passed = false;
    Lane::store_partial(scaled + s, lanes, Lane::multiply(normalizer, scale));
  }
  return passed ? 1 : 0;
}
