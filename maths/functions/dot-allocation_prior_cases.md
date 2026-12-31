<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Displayed prior conditional on allocation events

Converts the cases of [`.scalar_target()`](dot-scalar_target.md) to prior components for a random selector.

| | |
| --- | --- |
| Function | `.allocation_prior_cases()` in [R/prior-allocation.R](../../R/prior-allocation.R) |
| Refers to | [`.allocated_sd()`](dot-allocated_sd.md), [`.scalar_prior_cases()`](dot-scalar_prior_cases.md), [`.scalar_target()`](dot-scalar_target.md) |
| Referred to by | [`.allocated_sd()`](dot-allocated_sd.md), [`.prior_request()`](dot-prior_request.md), [`.random_prior()`](dot-random_prior.md), [`.scalar_prior_cases()`](dot-scalar_prior_cases.md) |
| Name also occurs in | `.block_prior()`, `.prior_request()`, `.random_prior()`, `.scale_prior()` |

## Model and estimand of the prior under a gate event

For root and gate states $`g`$ of probabilities $`p_g`$, let $`E`$
contain the defined states satisfying the requested conditioning. For
the reported quantity $`Y_g`$ the target measure is

```math
\sum_{g\in E}\frac{p_g}{\sum_{h\in E}p_h}\mathcal L(Y_g\mid g).
```

## Derivation

1. [`.scalar_prior_cases()`](dot-scalar_prior_cases.md) supplies the eligible branches. Divide each
   probability by `denominator`. A fixed case gives a point at `shift`.
2. Otherwise form the root $`b+aR`$ from `shift` and `slope`, keeping
   a pure scale outside the law. Complement reversed shares and combine
   the remaining beta splits with [`.allocated_sd()`](dot-allocated_sd.md).
   `BayesTools::bt_total_budget_fraction()` combines the splits of a divided total.
3. Apply `.square_sd()` for `power` two. `.weight_parts()` multiplies all
   masses by the enclosing probability when combining component lists.

## What must not change

Use the same event as the hypothesis, including structural zeros and ones.

## Decisions

None recorded

## Checks

* `tests/testthat/test-hypothesis-allocations.R`
