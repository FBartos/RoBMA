<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Tests of the total heterogeneity and of the share of the moderators

| | |
| --- | --- |
| Function | `.division_target()` in [R/scalar-evaluate.R](../../R/scalar-evaluate.R) |
| Refers to | [`.scalar_target()`](dot-scalar_target.md), [`.total_division()`](dot-total_division.md) |
| Referred to by | none |
| Name also occurs in | `.random_display()`, `.scalar_quantity()` |

## Model and estimand of the divided quantities

In [`.total_division()`](dot-total_division.md) let $`T`$ be the total heterogeneity of the included moderators and
the random effects and $`R^2=\sum_jV_j/T^2`$ the realized share of the included moderators.
$`R^2`$ is defined if $`T>0`$. It is zero without a moderator.

## Derivation

1. $`T`$ has a point at zero with probability one minus `total_inclusion` and
   the law of `BayesTools::bt_total_budget_total()` otherwise, which is `prior_heterogeneity`
   unless excluded moderators remove their shares.
2. `BayesTools::bt_total_budget_share()` gives the law of $`R^2`$ with an included
   moderator, and the probability of one given $`T>0`$. The point at zero has the rest.
3. Pair each case with the draws of its models. Conditional tests keep models
   with $`T>0`$ or with a moderator.

## What must not change

Models without heterogeneity do not define the share and are not a zero share.

## Decisions

`2026-12-31-heterogeneity-prior-is-the-total`

## Checks

`tests/testthat/test-total-heterogeneity.R`
