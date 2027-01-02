<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior measure requested by a parameter label

Selects the law for prior printing, plots and posterior overlays.

| | |
| --- | --- |
| Function | `.prior_request()` in [R/prior-display.R](../../R/prior-display.R) |
| Refers to | [`.allocation_prior_cases()`](dot-allocation_prior_cases.md), [`.axis_prior()`](dot-axis_prior.md), [`.linear_prior()`](dot-linear_prior.md), [`.prior_weights()`](dot-prior_weights.md), [`.random_prior()`](dot-random_prior.md), [`.scale_prior()`](dot-scale_prior.md) |
| Referred to by | [`.axis_prior()`](dot-axis_prior.md), [`.converted_parts()`](dot-converted_parts.md), [`.linear_prior()`](dot-linear_prior.md), [`.random_prior()`](dot-random_prior.md), [`.scale_prior()`](dot-scale_prior.md) |
| Name also occurs in | `.prior_panel()`, `print_prior.brma()` |

## Model and estimand of the prior of a reported parameter

Let $`M`$ denote a model or mixture branch with prior mass $`\pi_m`$
and declared parameter law $`P_m`$. For a reported quantity $`g_m`$
and the selected event $`E`$, the target prior is

```math
P(g\in A\mid E)=\frac{\sum_m\pi_m P_m(g_m\in A,E)}{\sum_m\pi_m P_m(E)}.
```

Use prior weights also when the object has posterior draws.

## Derivation

1. For a standalone mixture `BayesTools::bt_components()` takes the law
   and supplies component laws and weights. For a model use the requested
   inclusion event. A single model averaging its own spikes keeps both states.
2. With gated random totals, `tau_slab` precedes switching and `tau_total`
   and `tau2_total` report retained SD and variance. `tau` and `tau2`
   are the retained totals, as in tests and summaries. With a scale
   regression they are the SD and variance at the fitted origin, before switching,
   for both values of `standardized`. `exp(intercept)` and its logarithm move.
   A realized total or share uses [`.allocation_prior_cases()`](dot-allocation_prior_cases.md)
   or [`.random_prior()`](dot-random_prior.md). Explicit axes use [`.axis_prior()`](dot-axis_prior.md) and a scale
   intercept uses [`.scale_prior()`](dot-scale_prior.md). A paired midpoint takes its declared law.
3. For a level or coefficient form its fitted contrast row `W` on the
   requested basis. Restrict levels by `rows` where supplied. Pass the
   contribution weights and any dynamic source to [`.linear_prior()`](dot-linear_prior.md).
4. For PET or PEESE set the selected slope to zero in other branches.
   Conditional selection keeps only matching mechanisms. Renormalize
   `masses` over `keep`. For selection weights [`.prior_weights()`](dot-prior_weights.md) projects
   the branch laws onto the requested bins.

## What must not change

Keep the same design, event and SD owner as the corresponding reported quantity.
Separate a structural point from a continuous ordinate at the same value.

## Decisions

* `2027-01-01-adjusted-heterogeneity-at-the-mean`

## Checks

* `tests/testthat/test-prior-display.R`
* `tests/testthat/test-hypothesis-allocations.R`
* `tests/testthat/test-explicit-sd.R`
