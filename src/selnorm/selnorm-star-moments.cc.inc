// The linear planner's moment runs (selnorm-mixture-compression.h), one body
// instantiated per lane there (see selnorm-star-kernel.cc.inc for the form).
// A bin keeps eight logical partial sums at every width: component i of a run
// [begin, end) adds to logical lane (i - begin) % 8, an eight-component group
// being one AVX-512 pack, two AVX2 packs, four NEON packs or eight scalar
// steps, so every lane performs the same IEEE operations on every partial
// sum, each product rounded on its own. Inactive lanes of a short pack add
// zeros (no partial sum is a negative zero) and keep their range.

typedef SELNORM_STAR_LANE Lane;

// Finite and either zero or normal.
SELNORM_STAR_TARGET SELNORM_TAIL_INLINE Lane::Mask run_normal_or_zero(Lane::Value x)
{
  const Lane::Value magnitude = Lane::absolute(x);
  return Lane::both(Lane::less(magnitude, Lane::splat(std::numeric_limits<double>::infinity())),
    Lane::either(Lane::greater_equal(magnitude, Lane::splat(std::numeric_limits<double>::min())),
      Lane::equal(x, Lane::zero())));
}

// Moments of the retained components [begin, end) of one bin about `center`:
// weight c / largest (as c * inverse_largest), offset (mean - center) / sd (as a
// product with inverse_sd), powers and terms through the eighth, with the
// planner's range checks, added to the bin's lanes (lane_block doubles: the
// nine moments, the four odd absolute moments, the minimum and the maximum,
// eight lanes each); false on a failed check. `executed`, when given, receives
// the bit of this lane (1 << Lane::id), for the tests.
SELNORM_STAR_TARGET inline bool linear_run(double const *mean, double const *coefficient, std::size_t begin,
    std::size_t end, double inverse_largest, double inverse_sd, double center_value, double *lanes,
    unsigned *executed)
{
  if (executed != nullptr) *executed |= 1u << Lane::id;
  constexpr int packs = 8 / Lane::width;
  const Lane::Value zero = Lane::zero(), center = Lane::splat(center_value);
  const Lane::Value infinity = Lane::splat(std::numeric_limits<double>::infinity());
  const Lane::Value smallest = Lane::splat(std::numeric_limits<double>::min());
  const Lane::Value scale = Lane::splat(inverse_largest), inverse = Lane::splat(inverse_sd);
  Lane::Value moment[9][packs], absolute[4][packs], low[packs], high[packs];
  for (int p = 0; p < packs; ++p) {
    for (int k = 0; k <= 8; ++k) moment[k][p] = Lane::load(lanes + 8 * k + Lane::width * p);
    for (int k = 0; k < 4; ++k) absolute[k][p] = Lane::load(lanes + 8 * (9 + k) + Lane::width * p);
    low[p] = Lane::load(lanes + 104 + Lane::width * p);
    high[p] = Lane::load(lanes + 112 + Lane::width * p);
  }
  for (std::size_t start = begin; start < end; start += 8) {
    for (int p = 0; p < packs; ++p) {
      const std::size_t first = start + static_cast<std::size_t>(Lane::width) * p;
      if (first >= end) break;
      const int count = end - first < static_cast<std::size_t>(Lane::width) ? static_cast<int>(end - first) :
        Lane::width;
      const Lane::Mask active = Lane::first(count);
      const Lane::Value location = Lane::load_partial(mean + first, count, center_value);
      const Lane::Value weight = Lane::multiply(Lane::load_partial(coefficient + first, count, 0.0), scale);
      const Lane::Value offset = Lane::multiply(Lane::subtract(location, center), inverse);
      Lane::Mask valid = Lane::both(Lane::both(Lane::greater_equal(weight, smallest), Lane::less(weight, infinity)),
        run_normal_or_zero(offset));
      valid = Lane::but_not(Lane::but_not(Lane::equal(location, center), Lane::equal(offset, zero)), valid);
      Lane::Value power = offset, term = Lane::separate(Lane::multiply(weight, power));
      moment[0][p] = Lane::add(moment[0][p], weight);
      for (int k = 1; k <= 7; k += 2) {
        if (k > 1) {
          power = Lane::multiply(power, offset);
          term = Lane::separate(Lane::multiply(weight, power));
        }
        moment[k][p] = Lane::add(moment[k][p], term);
        absolute[k / 2][p] = Lane::add(absolute[k / 2][p], Lane::absolute(term));
        power = Lane::multiply(power, offset);
        term = Lane::separate(Lane::multiply(weight, power));
        moment[k + 1][p] = Lane::add(moment[k + 1][p], term);
      }
      const Lane::Mask power_zero = Lane::equal(power, zero);
      valid = Lane::both(valid, run_normal_or_zero(power));
      valid = Lane::but_not(Lane::but_not(Lane::equal(offset, zero), power_zero), valid);
      valid = Lane::both(valid, run_normal_or_zero(term));
      valid = Lane::but_not(Lane::but_not(power_zero, Lane::equal(term, zero)), valid);
      if (Lane::any(Lane::but_not(valid, active))) return false;
      low[p] = Lane::select(active, Lane::minimum(low[p], location), low[p]);
      high[p] = Lane::select(active, Lane::maximum(high[p], location), high[p]);
    }
  }
  for (int p = 0; p < packs; ++p) {
    for (int k = 0; k <= 8; ++k) Lane::store(lanes + 8 * k + Lane::width * p, moment[k][p]);
    for (int k = 0; k < 4; ++k) Lane::store(lanes + 8 * (9 + k) + Lane::width * p, absolute[k][p]);
    Lane::store(lanes + 104 + Lane::width * p, low[p]);
    Lane::store(lanes + 112 + Lane::width * p, high[p]);
  }
  return true;
}
