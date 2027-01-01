<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Priors for arm midpoints

Resolve the common prior law used independently for each pair.

| | |
| --- | --- |
| Function | `.midpoint()` in [R/outcomes.R](../../R/outcomes.R) |
| Refers to | [`.pair_log_rows()`](dot-pair_log_rows.md) |
| Referred to by | [`.latent_plan()`](dot-latent_plan.md) |
| Name also occurs in | `.resolve()` |

## Model and estimand of the midpoint prior

For OR, the midpoint on the link scale is $`\mathrm{logit}(\pi_i)`$
with a proper probability prior. For IRR the midpoint is a log rate
$`\phi_i`$. The two predictors in [`.pair_log_rows()`](dot-pair_log_rows.md) average to this
midpoint for every value of the contrast.

## Derivation

1. Use `prior_baserate` or $`\pi_i\sim\mathrm{Beta}(1,1)`$.
   Restrict an admissible unbounded continuous law to the probability
   interval, normalizing by its retained mass. Fixed probabilities are interior.
2. Use `prior_lograte` or $`\phi_i\sim N(c,s^2)`$ with `default_lograte.sd`
   as $`s`$. For pooled events `total` $`X`$ and exposure $`T`$,
   the common-rate score $`X-T e^c=0`$ gives `center` $`=\log X-\log T`$.
   Zero events require an explicit prior.
3. Pass `law` and the midpoint name to `BayesTools::bt_law_jags()` for validation.

## What must not change

The default Poisson center uses all retained counts. Deletion calculations
integrate against that fitted law, without re-estimating the center.

## Decisions

None recorded

## Checks

`tests/testthat/test-midpoint-grid.R`
