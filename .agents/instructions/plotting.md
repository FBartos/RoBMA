# Plotting

Use this guide for plot APIs, plot data, and base/ggplot renderers.

## Active rewrite contract

Every drawing operation, including lines, histograms and single-backend plots,
has a data-only route through `prepare_plot()`. The `bt_prepare_plot()` generic
delegates to that same resolver for fitted models and marginal results.
The numerical tables are plain versioned R records. Never retain callbacks,
environments, active graphics objects, model handles or a fit. The R adapter
`as_metafor_forest()` is a separate interface that keeps R callbacks for use
by metafor. For a portable forest, resolve coordinate transformations and
custom tick labels during preparation.

- `R/plot-draw.R`, `R/plot-bias.R`, `R/plot-bridge.R`, `R/plot-panels.R`, and
  `R/plot-selectors.R` own the preparation and drawing dispatch, model cells,
  density and diagnostic layers, observed publication-bias panels, overlays,
  and `bt_plot_spec` / `ggplot2::autoplot()` adapters (built on the shared
  BayesTools plotting core). Occupied models are calculated over all gates
  before selecting rows. Preserve chain and coordinate identity separately from
  legend text. Continuous densities and atom probabilities remain separate. Use
  the same probability scale for the main chart, its prior and any overlaid
  spikes.
- `R/marginal.R` supplies factor cell declarations to the projection and
  prior paths. Mixed interactions retain treatment reference cells when an
  exchangeable factor contributes. Use `R/prior-display.R` for prior-only
  models, joint prior requests and publication mechanisms.
- `R/plots-core.R`, `R/plots-draw.R`, `R/plots-forest.R`, `R/plots-funnel.R`,
  and `R/plots-regplot.R` own study-level displays. Product-rule funnels
  concern one independent new estimate at each standard error. Conditioned
  source variance moves its candidate mean, integrated variance enters its
  normalizer, and the reported standard error determines its selection cut.
  Average variances within occupied models for plug-in contours. Invert the
  posterior mixture CDF for predictive contours. A multi-member best-result
  rule requires a publication design. Keep regression sampling intervals
  separate from this hypothetical single-estimate target.
- `R/zplot.R` owns the histogram, fitted and extrapolated density layers.
  Each layer resolves its own numerical settings during preparation.
  Draw the supplied bins and curves directly, including both one-sided
  values at jumps. A direct zplot does not request undisplayed summaries.

Both renderers must use the same statistical results. Keep device-dependent
layout and style in the renderer. Verify numerical targets independently,
exercise both live calls and detached records, then redraw in a fresh
process without a fit or RNG changes. The focused tests are in
`tests/testthat/test-graphics*.R`, `test-plots.R`, `test-prior-display.R`
and `test-zplot*.R`. Snapshot approval remains a release activity.

## Historical implementation notes

The references below document earlier numerical targets and their original
implementation. Where an old helper, interface or policy differs, the
active rewrite contract above applies.

### Architecture

Resolve each random-effect quantity on the requested predictor scale before
selecting or describing its prior. `plot_prior()` and `print_prior()` use
the same selection. `parameter_declared_prior()` supplies identity priors
and the scalar source of a one-to-one transform, including the marginal of a
single factor-level SD. Use `parameter_prior_density()` for induced laws.
Per-quantity derivations name the root SD source as `print_prior(fit,
"random")` does (`sigma_common` for a mean-variance root, else
`sigma_total`) and write an original-scale SD whose key declares the scale
c as `c * <fitted derivation> [fitted]`. The common SD of a nested allocation
is the root source times its parent factors, and a gate-only SD the scale
prior times its gates, on both scales.
For fixed formula coefficients, original-scale printing and plotting use
the same BayesTools transformed prior law, including for prior-only objects.
For a term containing a mean-difference or orthonormal factor, the stored
factor contrasts and design determine the displayed cells, including in
interactions with a treatment prior on the fitted coefficients. Project
all columns on unchanged units, and one column after predictor unscaling.
Keep the original-scale refusal for transformed multi-coordinate terms.
Both plotted measures include structural reference-cell atoms. Original-scale
printing returns the projected laws by cell, including in multi-parameter results.
For a scalar affine or exponentiated affine transform, print its catalogued
weights, coordinate transforms and source priors. Otherwise describe the
returned measure using its atom probabilities and continuous density.
The full random specification retains its declarations on the original
scale when scaling applies only to fixed predictors or structured indices.

Follow the architecture of the plot family being changed. For plots supporting
both base graphics and ggplot2, keep statistical computation separate from
rendering:

1. public method validates and dispatches;
2. a data function computes backend-neutral plot data;
3. base and ggplot renderers consume that data.

Trace diagnostics delegate batching and rendering to BayesTools. Resolve the
selected mixture prior or allocation gate on the original fit. For a random
SD or variance, resolve the direct mixture owner with
`BayesTools::parameter_diagnostic_owner()`, including a shared factor
indicator or an ordered total's indicator. Combine that owner with any
declared allocation gate or slab indicator and require a unique owner.
The derived-draw view is for value diagnostics.

`plot_models()` indexes occupied full models from the indicators used by
`summary_models(type = "individual")` before selecting displayed rows.
Factor levels share the term's inclusion indicator and their signs use the
median after converting each draw to its displayed coefficient on the fitted
predictor scale. Predictor term/level display is independent
of component display. The type view uses declared hypotheses and groups bias
priors by mechanism (no bias, selection models, PET/PEESE). Individual rows
retain declared prior order, including null priors. BayesTools renders the
resulting probabilities and cells.

Keep each family’s data separate, including simple and single-backend displays.

When supported, `as_data = TRUE` returns the computed data without drawing.
Both renderers must use the same computed values. Base methods return
`invisible(NULL)`; ggplot methods return the plot object.

Normalize defaults shared by both backends once, in the dispatcher or a focused
options helper. Render semantic layers in the same order in both backends;
backend-specific styling must not change the represented quantities.

For ordered semantic targets, derive owners from selected catalog quantities'
`term` and `formula_parameter`, including group members, with
`JAGS_parameter_names()`. Intersect them with declared ordered priors before
requesting only those owners from `JAGS_ordered_parameter_spec()`; ordinary
targets do not request ordered metadata. Compare persisted catalog dependencies
with the selected specs' coefficient names. Leave
unspecified whole-factor prior line colors and types to BayesTools' matched
level styles. For selected ordered cells with `prior = TRUE`, resolve the scalar posterior color
(`col`, then `color`, then `colour`) and use it for an unspecified prior color
with a dashed line. In this scope, normalize prior color aliases with priority
`col`, `color`, then `colour`. Explicit prior colors and types, including aliases, win;
`linetype` takes precedence over `lty` in both backends. Preserve ordinary
targets' existing defaults.

For an ordered factor cell, retain the semantic marginal selected by its exact
catalog extraction weights, including its prior and aligned draw metadata.
Displayed contrast columns alone are not primitive ordered source draws; do not
re-evaluate that marginal through `parameter_draws()` on those columns.
At an actual scalar backend-source to display-target mapping, label a stored
qCMDE/IWMDE curve with the declared BayesTools plotted leaf and retain its source
parameter as provenance. Explicit precomputed plots require a matching selected
continuous curve; unavailable or wrong-target metadata cannot select KDE.

Ordered qCMDE and IWMDE use the public primitive projection and source
recipes. Both target the same conditional ordinate with their requested row
budgets. Direct rows supply a normalized conditional density to either method.
For other rows, qCMDE normalizes the conditional kernel and IWMDE uses
proposal weighting. Supplier/population classification
precedes chart selection and uses declared support and prior provenance.
Fixed and nonzero Bernoulli totals distinguish regular signed interior
contractions before endpoint exponents; uncertified interior limits remain typed
capabilities and a genuinely zero total retains its atom.
Admitted share-supplier endpoints use the allocation group of every nonzero
coefficient, even when their values differ, retaining within-group ratios and
the exact matching declared affine offset. Signed interiors keep their own chart.
An ordered constant-contribution certificate requires one declared total source
slice as well as the existing fixed-allocation/no-other-randomness guards.
Multiple slices retain ordinary uncertainty, including unavailable empirical
zero-variance diagnostics; equal observed contributions do not certify constancy.
Regular offsets with finite first but uncertified fourth reciprocal moments
use a positive block. Normalize source and block rows separately, replace only
the exact offset rows in the common contribution matrix, then aggregate and
compute chain/FPC uncertainty once. Preserve the strict sample alignment gate,
exact offset bits, per-row 0.025 numerical gate and separate atom measure.
Unknown suppliers or missing population precision certificates remain explicit
point capabilities; density curves omit only classified exact unavailable
points and retain their reasons. Keep log/scaled contributions under underflow.
Ordinary IWMDE half-bounded weights fit natural distance on declared row
supports and normalize compact Normal intervals by their actual endpoints.
Transient row-aligned zero certificates admit only valid out-of-proposal-support
draws; preserve their original denominator, chain and conditioning population.
Finite closed-support omega conditioners retain raw endpoints. These fitted
proposals do not certify global second moments or proposal-learning uncertainty.
Lattice qCMDE normalization caches row-resolution estimates from the nested-grid
maximum: the Gaussian physical width divided by that point's chart Jacobian,
or the existing log-density second difference when no kernel is available.
The component is `e / (1 - e)`, with `e = 2 exp(-2 pi^2 (s_z / h_z)^2)` at
the nested spacing, combined by actual ordinate shares. Unknown widths remain
unavailable; nonlattice normalizers contribute zero. The combined stability
metric is an error estimate, not a rigorous bound. Ordered source ratio errors
include this component in their denominator proof and report it without adding
it a second time to the stability gate.
Block capabilities must match the invariant diagonal Gaussian geometry and its
literal Normal/Gamma prior scope. Finite-upper Gamma share inverse suppliers
with no validated route are classified before denominator work. Unselected,
source-state-free blocks may complete literal untruncated Gamma shape 1/2
masses only within the score/conditioning and prospective arithmetic reserve;
retain effective-prior, method and fallback evidence in the row counts. Rejected
completion scales never enter the existing CDF floating-error ledger. Selected
blocks retain the original native selection correction at every source node.
Apply block prior-family eligibility only to resolved block components; raw,
zero and atomic components keep their existing routes. Missing MCMC uncertainty
at some ordered evaluations retains the original selected-row scope with partial
status and reason. Preserve available per-value metrics, reject incomplete
curve availability, and keep affected point precision flags false. Distinguish
these missing metrics from finite log MCSE with absolute representation underflow.

Use `.outcome_data_yi()`, `.outcome_data_sei()`,
`.outcome_data_vi()`, and `.outcome_data_weights()` instead of direct fitted
object access.

## Publication-Bias Semantics

User-facing `sampling_bias` means whether the displayed sampling distribution
includes publication bias:

- `sampling_bias = TRUE`: show the distribution users would observe;
- `sampling_bias = FALSE`: show the bias-adjusted distribution.

When delegating to `predict.brma()`, this maps to
`bias_adjusted = !sampling_bias`. Preserve this semantic in funnel and
regression plots. Selection branches must use `.selection_context()`.

## Predictive Targets

Use the prediction notation and two-axis contract in
[multivariate-targets.md](multivariate-targets.md).
Regression/forest prediction intervals, normal-model outcome-mode funnel
contours, and default z-plots target marginal new effects or responses.
Regplot's covariance adapter supplies no implicit fitted-row mapping; the
row-indexed scale-source callback of the fitted design evaluates a new grid
directly, and prediction, mapping, source, monitoring and callback errors
propagate unchanged.
GLMM funnel contours and regression sampling bands are explicitly descriptive
normal effect-size approximations, not discrete response predictions.
Plug-in funnel heterogeneity uses the within-model RMS SD, with integrated and
conditioned components averaged as variances. Location/bias parameters use their
within-model posterior means. Posterior-predictive funnels still average CDFs
over draws before inversion.
Residual-mode plots inherit the explicitly requested residual conditioning
depth; LOO-PIT remains the deletion-conditioned LOO target. Do not infer
conditioning from whether a plot evaluates fitted rows or an explicit grid.

Selected zplots may reuse checked point-context projections at retained-context
QMC nodes. Preserve the full event at each node, the outer node sequence and
the existing fallback for unsupported covariance geometry. Carry the inner
absolute density and normalization errors through the positive outer weights;
include their effects on MCSE and refinement changes before checking the outer
curve's peak. Standalone point contexts retain their relative-error requirement.

## Credible Bands

Pointwise credible bands of a curve over a grid (the continuous `regplot()`
band and the `zplot()` density bands) are Harrell-Davis quantiles of the
posterior draws, `BayesTools::harrell_davis_quantile()`, so that they are
smooth along the grid. Scalar intervals (categorical `regplot()` levels),
prediction and sampling intervals (posterior predictive mixture quantiles), and
step bands keep their own estimators; document the estimator where a band is
described.

The native mixture inverter behind these quantiles (`funnel()`, `bfunnel()`,
`regplot()`) prepares its row plans in parallel and sums the mixture CDF in
fixed 4,096-row blocks, block sums in order, so a quantile is identical at every
thread count. In mixtures of hundreds of thousands of rows (`bfunnel()` expands
conditioned sources by quadrature) the summation order alone moves contour
quantiles by about `1e-12`.

## API and Verification

Ordinary qCMDE/IWMDE rows compose the existing numerical ordered-prior kernel
with the remaining ordinary priors. Cache identities preserve exact inclusion
indicators, including zero; selected components retain their strict validation.
Dependent vector priors use their full joint density and leave unused scalar
focal baselines unavailable. Ordered expression nuisance terms retain the
existing typed ordered-expression refusal for the requested target.

Use `plot_type = "base"` or `"ggplot"` where both backends are available.
Keep released plotting arguments working for the compatibility periods in
[model-interface.md](model-interface.md).
Posterior plots pass explicit limits in display coordinates with
`transformation_settings = TRUE`; prior-facing plots keep their source-coordinate
contract with `FALSE`. Automatic prior windows remain BayesTools-owned.

Forward whole-factor posterior `level` and `individual` selections to
BayesTools with the complete mixed posterior and palette. The default factor
layout overlays levels. Preserve individual coefficient plots for PET, PEESE
and omega. Catalog selectors such as `group[level]` still use the semantic
cell's marginal, including structural reference cells.
qCMDE and IWMDE use `posterior_factor_columns()` to estimate and check the
selected columns. A declared atom-only marginal requires no continuous curve.
Coordinate the first release of this interface with BayesTools. RoBMA 4.1.1
passes `individual = TRUE` for whole factors internally, so pairing it with
the updated BayesTools splits its default whole-factor plots.

Test computed plot data and dispatch separately, then retain representative
human-reviewed visual snapshots for both backends. Structural or render-only
checks do not replace visual regression. See `testing.md`.

Current split implementations live in `R/funnel-*.R`, `R/regplot-*.R`, and
`R/zplot-*.R`. Inspect the current family before adding files or helpers.

Direct zplots share validation and metadata preparation with `as_zplot()` but
do not compute undisplayed summaries. Explicit `as_zplot()` objects retain their
full summaries; custom `as_zplot()` conversions retain generic dispatch.
`summary_max_samples` remains validated for compatibility in direct plotting.
Figure-specific numerical failures still propagate.

The joint-factor zplot loop projects all draws of a block in one native call,
parallel over draws (`src/selnorm/zplot-context.cc`). It ports
`.zplot_context_projection()` statement by statement, including R's long-double
reductions, the BLAS/LAPACK routines behind `chol()`, `%*%` and `norm()`, and
byte-compiled `exp()`/`expm1()`/`log1p()` (library calls for scalars, R's
small-argument shortcuts for vectors); with R's reference BLAS and LAPACK the
results are identical to the R controller, and a non-default `matprod` option
keeps the R controller. Draws needing main-thread work (Gaussian resolution
bounds through Rmath `pgamma`, or interruptible uniform-weight densities) pause
and the main thread does it between rounds, one bounded group of draws at a
time.
Change the R controller and the port together;
`test-00-zplot-context-native.R` pins them.

Both controllers call one star kernel (`cpp_selnorm_context_star_projection`),
which first tries a double-precision path (`selnorm-star-lean.cc.inc`) for the
same finite rule, compression plan and outputs: the same step normalizers in
the original path's batches (a row, or a row and common node) and routes
(bounded two-bin table, telescoped batch, per-node form; a failing telescoped
batch moves only itself to the per-node form), the route and its constants
decided once per row (`cpp_selnorm_star_normalizer_row`) and each batch
evaluated in one pass that also forms the child locations (the original
path's expression, so a build that contracts it into a fused multiply-add
fuses both paths alike) and multiplies the group product, each value
scaled exactly by the power of two at or
above the largest weight; linear products, companions and coefficients in
double with node integrals in long double; the planner's omission, bins,
moments, polynomials and tail radii from linear weights; and grid points from
exact Gaussian ordinates with the guarded double Horner, each point's sum
multiplied by its grid weight once in long double. Its guards depend only on
the call's static inputs and context scales (telescoped step product rule,
finite positive weights with k-fold scaled products in range, normal
quadrature weights, no raw-rule cache, direct normalizer values, context
scales finite and at most 2^1000 with the largest collecting one at least
2^-64), never on the grid, the allowance or threads. It stages every output and
writes them only after the original path's final checks pass; a guard, an
exception or a failed check writes nothing and runs the original path. A row
the linear planner declines, and every row of a call with zero allowance or
fewer than 16 grid points, uses the original row evaluator on the logarithms
of its coefficients (its workspace, the grid's Gaussian recurrence and log
weights, is built when a row of the call first needs it); coefficients that underflowed below 2^-1000 reach it as
zeros, charged to the density error and the omitted mass. Every new rounding
source is charged to `compression_error`: each coefficient's relative error
(k + 7 double operations, plus A's own error for own normalizers), the
omitted-coefficient bound, double offsets (32 instead of 24 epsilons per
component), ordinates and their products, the double point sums, and one
smallest normal double per retained component at a point for terms that
underflow before the grid weight. Double rounding of the returned raw
log-normalizers (order k u) is outside the ledger on both paths. In a
contracting build the telescoped batch rounds as the original batch routine
does: the scalar lane writes its expression (`contribution = difference *
tail`, added to the normalizer and, as an absolute value, to the magnitude),
an out-of-line probe of that expression (`star_normalizer_step_fused()`)
tells whether the build fuses the normalizer sum, and the vector lanes then
fuse it explicitly or round the product first, the magnitude always adding
the rounded product, so values and accept/retry decisions match the original
routine run with the same tails. That routine's vector tails are those of
the older helpers, which exist only in GCC x86-64 builds, where they are the
vector lanes' own, bit for bit. Where a build has none (clang on x86-64,
AArch64) it uses the scalar lane's tails, which differ from a vector lane's
in the last bits (below), and its 1e-8 magnitude check admits cancellation
that amplifies that difference up to 1e8 times. In those builds a vector lane
keeps a telescoped batch only if every value exceeds 2^-10 of its magnitude
and hands any other batch to the scalar lane's body, which is that routine's
computation bit for bit: a kept value differs from the routine's by at most
the tails' difference amplified 2^10 times (about 1e-12 relative, not charged
to `compression_error`), and the accept/retry decision is always the
routine's (a kept batch is far from the 1e-8 limit in both). The trace of
such a batch lists both bodies; GCC x86-64 builds keep every batch in its
lane.
The bounded two-bin normalizers are the same quantities, not the same bits,
there: the original path's `last + difference * probability` may fuse while
every star lane rounds the product separately (measured at most 6e-14 of
peak, 5% of the reported error). The star kernels (normalizer batches, grid
groups, Gaussian ordinates, coefficient emission, planner moment runs) each
have one arithmetic body (`selnorm-star-normalizer.cc.inc`,
`selnorm-star-kernel.cc.inc`, `selnorm-star-moments.cc.inc`) instantiated per
lane with small lane operations (`selnorm-star-lanes.h`: loads, stores,
explicit fused multiply-adds, rounding barriers, masks, table rows loaded and
transposed); every function with intrinsics has its own `target` attribute
and no lambda. The lanes behind `star_lane()` are the scalar lane (0)
everywhere; AVX2 (1, four wide) in x86-64 builds by GCC or clang and AVX-512
(2, eight wide) in those by GCC, chosen at run time from the CPU (clang 19.1.7
rejected the 512-bit intrinsics and the `"+v"` barrier on baseline x86-64
targets without the `evex512` feature, while a clang 21.1.8 Linux build
compiled and ran the lane; rather than follow clang versions, the AVX-512 lane,
its tail-kernel copy and its barrier are guarded from clang's parser,
`SELNORM_STAR_HAS_AVX512`); and NEON (3, two wide) in
AArch64 builds by GCC or clang whose target has Advanced SIMD (`__ARM_NEON`;
part of the base architecture, so every build that does not disable it).
Other compilers, architectures and targets use the scalar lane, and the lane
report (`neon`, `advanced_simd`) says so. The
vector lanes evaluate the tail kernel (exponential, Gaussian ordinate,
rational upper tail) through their own attribute-based copies, not the GCC
target regions of `selnorm-tail.h`, which serve the older helpers on GCC
x86-64 only. The planner keeps eight logical partial sums at every width
(two AVX2 or four NEON packs per eight components, the same lane assignment,
reduction tree, min/max operand order and signed zeros). The scalar lane
keeps each quantity's original routine: `std::fma` where the original scalar
loops use it, `selnorm_fma` for the bounded score, the library `erfc`. The
lanes build bit-identical locations, moments and plans from identical inputs:
the vector lanes fuse a location exactly when the build fuses the scalar
expression (`star_lean_location_fused()`; clang contracts it by default on
AArch64), and planner and Horner products stay unfused in every lane (rounding
barriers that GCC and clang both keep). Grid scores
(`fma(z, sei, -center) / sd`) are identical across lanes where the scalar
lane's `std::fma` is correctly rounded, as the vector lanes' hardware FMA is
(hardware FMA, glibc, Apple's libm). MinGW's library `fma`, which an x86-64
Windows build without FMA in its target (R's default there) calls, is not: it
splits both factors into 26-bit halves and rounds `-center` plus the high
product and the sum of the cross products separately, an error of up to about
2^-23 u |z * sei| (u = 2^-53) besides a few roundings of the result. Such a
build calls it for the scalar lane's affine scores (grid, ordinates, the
telescoped batch's tail arguments; that lane runs automatically on a CPU
without AVX2 or FMA, and at cap 2), and in the original path for the batch
routine's tail arguments on a CPU without AVX2 or FMA and, through
`selnorm_fma`, for the grid and bounded scores on a CPU without AVX or FMA
(elsewhere both use the hardware instruction). The scalar lane's grid score
then differs from the correctly rounded one by at most
6u|t| + 2^-23 u |z * sei| / sd (largest ratio 0.56 on 20,000 random inputs):
relative to the score, the second term is amplified by about
|center| / |z * sei - center|. No charge covers this error, in either path, so
it is outside the reported error. Within the score guard (|t| <= 37.5193),
|z * sei| / sd <= |center| / sd + 37.52, so the second term stays below
1.4e-20 for |center| / sd up to 1e3 and below 1.4e-17 up to 1e6: the score is
off by a few roundings and the ordinate by at most 5e-16 of its peak; the term
reaches 1e-13 of the peak near |center| / sd = 1e10. On the review's admitted
synthetic input (effect 9.05e8, SE 1.03e-6, |z * sei| / sd near 1e15) the
scalar score was 3.4e-9 off (bound 1.2e-8) and the scalar lane's curve 8.3e-10
from the vector lanes' (peak 0.40), while their reported absolute bounds summed
to 7.9e-13. Lanes with hardware FMA (AVX2, AVX-512, NEON) form the correctly
rounded score and carry no such error. Grid routing (which weighted points a
group adds and which it lists as pending for the scalar point evaluator, which
may omit a point within the planned tail bound, evaluate the polynomial in
double or long double, or sum the original components) agrees across lanes
except at the thresholds of the score guard (|t| within the Cephes cut
37.5193, normal or zero), the Horner guards (every product and sum normal, or
an exact zero of zero operands) and the final product guard (polynomial times
ordinate positive and finite), where a difference in the score or a last-bit
difference in the Gaussian ordinate can move a point. The lane tests pin two
such points: with MinGW's `fma` the scalar lane adds a point at score
-37.519144 that the vector lanes, at the correctly rounded -37.519318, list as
pending; at identical scores the vector lanes' ordinate, one ulp above the
scalar lane's, rounds a product next to 2^-1075 up to 2^-1074 (added) where
the scalar lane's rounds to zero (pending). At identical scores every such
point stays on an existing route, added within the charged bounds (a product
below the smallest normal is inside the underflow charge), pending, or
evaluated from the original components, so the result stays inside the
reported error, and grid sums differ in the last bits through the Gaussian
ordinate (below; the review measured 365 of 1,824 sums, at most 4.3e-16
relative). Apart from that score, values differ only where an existing
primitive differs by lane, within the charged bounds: in the bounded two-bin
route at 6 <= |score| < 8 (the scalar lane's library `erfc` against the vector
lanes' rational tail), and at every score outside the table when the smaller
weight is exactly the smallest normal, below the step value's weight guard;
in the telescoped batch at any score, as in the older tail kernel it inherits
(its scalar instantiation writes the rational polynomials' Horner steps as
plain products and sums, which round separately unless the build contracts
them, and keeps Cody's split ordinate; the vector ones fuse the steps and
compensate the square; about 1e-15 relative at most, at 3,214 of 25,001
central scores in the review's sweep on x86-64); and in the grid's Gaussian
ordinate (Cody's split
against the compensated square). AVX2 and AVX-512 agree bit for bit
everywhere, and the bounded route's table (|score| < 6) and, under the step
value's weight guard (the smaller weight above the smallest normal), its step
values (|score| >= 8) agree in every lane. At that floor the scalar lane can
accept where a vector lane declines: at score 37.6 the library `erfc` leaves a
subnormal tail above the smallest normal, while the rational tail, beyond its
range, gives zero and the normalizer fails its check (the double path's weight
range excludes the floor). The lane tests pin both, the floor included,
compare each vector lane the build has with the scalar lane and assert which
lane's body ran in each star kernel (normalizer batches, grid groups,
coefficient emission, planner moment runs, Gaussian ordinates), so an
accidental scalar dispatch fails. The test and timing cap
`RoBMA_selnorm_star_lanes` (0 automatic, 1 no AVX-512, 2 scalar; in clang
x86-64 builds 0 and 1 select AVX2, on AArch64 NEON) limits the star lanes
only: a star call reads `star_lane()` once and passes that lane to every star
kernel it reaches (normalizer batches, emission, planner runs, grid groups,
Gaussian ordinates), so one build reproduces each lane of the double path,
while every other kernel (the older tail helpers of the likelihood, of the
selection-adjusted z-curve density and of the original path a star call may
fall back to) keeps the CPU's dispatch. A capped `zplot()` therefore matches
a CPU without those lanes in its star calls, not in the last bits of the
curve where those helpers enter it (at most 6e-17 of peak on the Assink fits
at cap 2 on x86-64).
`test-00-zplot-star-lean.R` pins both paths, the row routes (`lean_rows`), the
lanes and a plain-R finite-rule oracle.

Point-context raw-rule caches are local to one projection controller and keyed
by the complete original inputs and numerical policy. Reuse raw rule quantities,
not normalized or compressed curves under a changed denominator. Preserve the
original coefficient arithmetic, raw masses and complete error ledger; a memory
cap or stale key returns to the uncached computation without relaxing checks.
The native controller's node cache (`SelNormStarNodeCache`, one per draw)
follows the same rule for the double path: a mass-only star call keeps its
contexts' scaled step normalizers, group products, node integrals and raw A,
and a later call of the draw whose inputs equal them value for value
(contexts, covariance, selection scales, weights, partition, inner rule,
primitive policy and lane) reads them and forms its coefficients with its own
denominators. Entries stop at 64 MiB per draw, counting everything an entry
keeps (key, node work, their vector objects and the entry record, with
overflow-checked arithmetic; allocator bookkeeping aside), and live for one
step of the draw's controller (released when it finishes or suspends), so at
most one cache per thread exists; a miss or a full cache recomputes, so
results do not depend on the cache or the thread count, and the R
controller, which has no cache, gives the same answers.
