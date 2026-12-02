// Shared arithmetic bodies of the zplot star kernels, instantiated per lane.
//
// Included from selnorm-star-lean.cc.inc inside a namespace of its own, with
// SELNORM_STAR_LANE naming the lane's operations (selnorm-star-lanes.h) and
// SELNORM_STAR_TARGET its target attribute (empty for the scalar lane). Every
// function here carries that attribute and none uses a lambda, so a compiler
// that does not propagate targets into nested functions sees the same code.
// The bodies fix the IEEE operations and their order for each value; the lanes
// only decide how many values one operation handles, so every lane returns the
// same bits from the same inputs, apart from the lane's own Gaussian ordinate
// (selnorm-tail.h: the vector lanes compensate the square with a fused
// multiply-add, the scalar lane keeps Cody's split) and the scalar lane's
// std::fma where the platform's is not correctly rounded (MinGW's software
// fma).

typedef SELNORM_STAR_LANE Lane;

// Finite and either zero or normal.
SELNORM_STAR_TARGET SELNORM_TAIL_INLINE Lane::Mask normal_or_zero(Lane::Value x)
{
  const Lane::Value magnitude = Lane::absolute(x);
  return Lane::both(Lane::less(magnitude, Lane::splat(std::numeric_limits<double>::infinity())),
    Lane::either(Lane::greater_equal(magnitude, Lane::splat(std::numeric_limits<double>::min())),
      Lane::equal(x, Lane::zero())));
}

// Finite and normal (zero excluded).
SELNORM_STAR_TARGET SELNORM_TAIL_INLINE Lane::Mask is_normal(Lane::Value x)
{
  const Lane::Value magnitude = Lane::absolute(x);
  return Lane::both(Lane::less(magnitude, Lane::splat(std::numeric_limits<double>::infinity())),
    Lane::greater_equal(magnitude, Lane::splat(std::numeric_limits<double>::min())));
}

// A moment group's polynomial points over [first, last) of the grid: t =
// fma(z, sei, -center) / sd, the guarded double Horner of
// selnorm_gaussian_moment_point (every product rounded on its own, every
// intermediate normal or an exact zero, |t| within the Cephes range), the
// Gaussian ordinate, and accum[i] += p(t) exp(-t^2/2) at every point with a
// positive grid weight where every guard holds and the value is positive. The
// grid weight itself is applied once per point by the caller. Every other
// weighted point is listed in `pending`, in increasing order, for the scalar
// point evaluator (which may omit it within the planned tail bound, evaluate
// the polynomial in double or long double, or sum the original components);
// the count is returned. A short last pack reads and writes only its own
// points, so a point's value never depends on where a pack starts. The scores
// go through `scores` (last - first values) in a loop of their own, which
// keeps the scalar lane's fma call out of the Horner loop; a guard checks the
// common case (a normal intermediate) first and the exact-zero exceptions only
// when some lane needs them. Lanes add and list the same points except at a
// guard's threshold, where a difference in the score (the scalar lane's
// std::fma) or a last-bit difference in the Gaussian ordinate can move a point
// between the two. `executed`, when given, receives the bit of this lane
// (1 << Lane::id), for the tests.
SELNORM_STAR_TARGET int grid_group(const double *z, const double *weight, int first, int last,
    double sei, double center, double sd, const double *coefficient, double *accum, int *pending,
    double *scores, unsigned *executed)
{
  if (executed != nullptr) *executed |= 1u << Lane::id;
  const Lane::Value zero = Lane::zero();
  const Lane::Value infinity = Lane::splat(std::numeric_limits<double>::infinity());
  const Lane::Value cut = Lane::splat(selnorm_tail::tail_cut);
  const Lane::Value scale = Lane::splat(sei), shift = Lane::splat(-center), divisor = Lane::splat(sd);
  for (int start = first; start < last; start += Lane::width) {
    const int lanes = last - start < Lane::width ? last - start : Lane::width;
    Lane::store_partial(scores + (start - first), lanes,
      Lane::divide(Lane::fused(Lane::load_partial(z + start, lanes, z[start]), scale, shift), divisor));
  }
  int count = 0;
  for (int start = first; start < last; start += Lane::width) {
    const int lanes = last - start < Lane::width ? last - start : Lane::width;
    // Points without a positive grid weight are neither evaluated nor listed.
    const Lane::Mask weighted = Lane::greater(Lane::load_partial(weight + start, lanes, 0.0), zero);
    if (!Lane::any(weighted)) continue;
    const Lane::Value t = Lane::load_partial(scores + (start - first), lanes, scores[start - first]);
    const Lane::Mask t_zero = Lane::equal(t, zero);
    Lane::Mask safe = Lane::both(weighted,
      Lane::both(normal_or_zero(t), Lane::less_equal(Lane::absolute(t), cut)));
    Lane::Value result = Lane::splat(coefficient[7]);
    for (int k = 6; k >= 0 && Lane::any(safe); --k) {
      const Lane::Value product = Lane::separate(Lane::multiply(result, t));
      // A normal product passes; otherwise only an exact zero of a zero factor.
      Lane::Mask normal = is_normal(product);
      if (Lane::any(Lane::but_not(normal, safe))) {
        safe = Lane::both(safe, Lane::either(normal, Lane::both(Lane::equal(product, zero),
          Lane::either(Lane::equal(result, zero), t_zero))));
      }
      const Lane::Value next = Lane::add(product, Lane::splat(coefficient[k]));
      // A normal sum passes; otherwise only an exact zero of two zeros.
      normal = is_normal(next);
      if (Lane::any(Lane::but_not(normal, safe))) {
        safe = Lane::both(safe, Lane::either(normal, coefficient[k] == 0 ?
          Lane::both(Lane::equal(next, zero), Lane::equal(product, zero)) : Lane::constant(false)));
      }
      result = next;
    }
    if (Lane::any(safe)) {
      const Lane::Value value = Lane::separate(Lane::multiply(result, Lane::gaussian_ordinate(t)));
      safe = Lane::both(safe, Lane::both(Lane::greater(result, zero),
        Lane::both(Lane::greater(value, zero), Lane::less(value, infinity))));
      Lane::accumulate(accum + start, lanes, safe, value);
    }
    unsigned left = Lane::bits(Lane::but_not(safe, weighted));
    while (left != 0u) {
      pending[count++] = start + __builtin_ctz(left);
      left &= left - 1u;
    }
  }
  return count;
}

// Standard-normal ordinates at affine scores over [0, count): t[i] = fma(z[i],
// scale, -center) / sd (correctly rounded in the vector lanes and wherever the
// scalar lane's std::fma is; MinGW's library fma is not, and its error, which
// the cancellation in z * scale - center amplifies, is not charged: see
// plotting.md), and ordinate[i] = exp(-t[i]^2/2) by the lane's Gaussian
// ordinate where |t[i]| <= tail_cut (the Cephes range; zero elsewhere, where
// the caller takes the library exponential). Points
// outside that range enter the ordinate as zeros, so the scalar lane's
// integer conversions stay in range. A short last pack reads and writes only
// its own points, so a value never depends on the batch around it.
// `executed` as in grid_group.
SELNORM_STAR_TARGET void ordinates(const double *z, std::size_t count, double scale, double center, double sd,
    double *t, double *ordinate, unsigned *executed)
{
  if (executed != nullptr) *executed |= 1u << Lane::id;
  const Lane::Value zero = Lane::zero(), cut = Lane::splat(selnorm_tail::tail_cut);
  const Lane::Value slope = Lane::splat(scale), shift = Lane::splat(-center), divisor = Lane::splat(sd);
  for (std::size_t s = 0; s < count; s += Lane::width) {
    const int lanes = count - s < static_cast<std::size_t>(Lane::width) ? static_cast<int>(count - s) : Lane::width;
    const Lane::Value score = Lane::divide(Lane::fused(Lane::load_partial(z + s, lanes, 0.0), slope, shift), divisor);
    const Lane::Mask inside = Lane::less_equal(Lane::absolute(score), cut);
    Lane::store_partial(t + s, lanes, score);
    Lane::store_partial(ordinate + s, lanes,
      Lane::select(inside, Lane::gaussian_ordinate(Lane::select(inside, score, zero)), zero));
  }
}

// Coefficients target[i] = scale[i] * (product[i] / factor[i]); those below
// `underflow` (or not a number) become zero and are counted. `executed` as in
// grid_group.
SELNORM_STAR_TARGET std::size_t emit(const double *scale, const double *product, const double *factor,
    std::size_t count, double underflow, double *target, unsigned *executed)
{
  if (executed != nullptr) *executed |= 1u << Lane::id;
  const Lane::Value limit = Lane::splat(underflow), zero = Lane::zero();
  std::size_t small = 0;
  for (std::size_t s = 0; s < count; s += Lane::width) {
    const int lanes = count - s < static_cast<std::size_t>(Lane::width) ? static_cast<int>(count - s) : Lane::width;
    const Lane::Value value = Lane::multiply(Lane::load_partial(scale + s, lanes, 1.0),
      Lane::divide(Lane::load_partial(product + s, lanes, 1.0), Lane::load_partial(factor + s, lanes, 1.0)));
    const Lane::Mask kept = Lane::greater_equal(value, limit);
    small += static_cast<std::size_t>(__builtin_popcount(Lane::bits(Lane::but_not(kept, Lane::first(lanes)))));
    Lane::store_partial(target + s, lanes, Lane::select(kept, value, zero));
  }
  return small;
}
