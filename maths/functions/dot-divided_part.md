<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior of an allocated part of a divided total

| | |
| --- | --- |
| Function | `.divided_part()` in [R/scalar-case.R](../../R/scalar-case.R) |
| Refers to | [`.total_division()`](dot-total_division.md) |
| Referred to by | [`.scalar_prior_cases()`](dot-scalar_prior_cases.md), [`.scalar_target()`](dot-scalar_target.md), [`.scale_target()`](dot-scale_target.md) |
| Name also occurs in | `.scalar_prior_cases()` |

## Model and estimand of a part of the remaining heterogeneity

If [`.total_division()`](dot-total_division.md) divides the total heterogeneity $`T`$, the SD of a random effect with
shares $`U_k`$ of $`\tau^2`$ is

```math
S=h(\gamma)\,T\sqrt{\frac{(1-R^2)\prod_kU_k}{c(\psi)}},
```

where $`h`$ moves the scale intercept to the original units (one in fitted units
and for the names of an SD).

## Derivation

1. For a constant $`c`$ the shares are independent of $`(T,R^2)`$.
   `BayesTools::bt_total_budget_fraction()` multiplies the law of $`\tau`$ by
   their square roots. Take the complement of a reversed share.
2. Otherwise $`c`$ depends on the same shares and slopes. Draw them from their
   priors, set them in the draw, and pass $`\log(h\sqrt{\prod_kU_k})`$
   to `BayesTools::bt_total_budget_part()`, which divides by $`\sqrt c`$.

## What must not change

Use the same draws of the shares and slopes in $`h`$, $`U_k`$ and $`c`$.

## Decisions

None recorded

## Checks

`tests/testthat/test-total-heterogeneity.R`
