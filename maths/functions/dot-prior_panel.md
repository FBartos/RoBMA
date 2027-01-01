<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior band for a publication bias mechanism

Prepares standalone PET and PEESE bands or assembles prior layers for `.prior_record()`.

| | |
| --- | --- |
| Function | `.prior_panel()` in [R/prior-display.R](../../R/prior-display.R) |
| Refers to | [`.prior_density_parts()`](dot-prior_density_parts.md) |
| Referred to by | [`.plot_prior_overlay()`](dot-plot_prior_overlay.md) |
| Name also occurs in | `.plot_prior_overlay()`, `.prepare_plot_impl()`, `.prior_record()` |

## Model and estimand of the shift at a given standard error

For a slope $`B`$ with the declared prior and standard error $`s\ge0`$,
the standalone shift from zero is $`D(s)=B s^k`$ with $`k=1`$
for PET and $`k=2`$ for PEESE. The combined model band uses fitted
effect units and zero intercept. Each mechanism contributes its prior
weight, with shift `fit$bias$sign` times $`D(s)`$ for PET or PEESE
and zero otherwise. Conditional bands renormalize over PET and PEESE.
Display the median and central 95 percent prior interval at each standard error.

## Derivation

1. `BayesTools::bt_quantile()` returns `qs` for the slope at probabilities
   0.025, 0.5 and 0.975. As `scale_x` is nonnegative, the displayed
   quantiles are $`g(s^k Q_B(p))`$ for an increasing link $`g`$.
2. For the combined band `.bias_prior_curve()` partitions 10,000 midpoint
   probabilities by mechanism weight, rescales within each branch for
   the slope quantile and takes type-1 quantiles of the resulting shifts.
   Selection bins repeat their summaries at both ends.
3. For scalar panels use [`.prior_density_parts()`](dot-prior_density_parts.md). To draw spikes on a
   common axis, scale their heights by `ratio`, the largest curve height
   divided by the largest mass when both are available, otherwise one.

## What must not change

Keep the shift separate from the intercept and selection probabilities.
Only `mass` represents spike probability.

## Decisions

None recorded

## Checks

* `tests/testthat/test-prior-display.R`
