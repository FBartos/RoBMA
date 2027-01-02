<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Models that an inclusion probability counts

Selects the draws for [`.inclusion_row()`](dot-inclusion_row.md) and the estimates of scale predictors.

| | |
| --- | --- |
| Function | `.inclusion_scope()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`.inclusion_row()`](dot-inclusion_row.md) |
| Referred to by | [`.inclusion_row()`](dot-inclusion_row.md) |
| Name also occurs in | `.inclusion_probability()`, `summary.brma()`, `summary_models.RoBMA()` |

## Model and estimand of conditional inclusion

Let $`H`$ be the event of a positive heterogeneity SD. A scale predictor multiplies this SD and the
allocation $`\rho`$ divides its variance, so that both have no effect outside $`H`$. With the indicator
$`I`$ of such a term report $`\Pr(I\mid H,y)`$, $`E[\beta\mid H,y]`$ and $`E[\beta\mid I,H,y]`$. A moderator under
a joint prior with the total uses the event that the total is included.

## Derivation

1. $`I`$ and $`H`$ are independent a priori, so that $`\Pr(I\mid H)=\Pr(I)`$ stays the stated probability. The
   Bayes factor is the ratio of the odds of $`I`$ given $`H`$.
2. Outside $`H`$ the likelihood does not depend on $`I`$ and $`\beta`$. These draws only repeat the prior
   and would pull the Bayes factor to one.
3. With several scale formulas $`H`$ is the event of the SD of the own formula, from `.scale_rows()`.

## What must not change

Summaries, draws, plots, tests and deletion diagnostics use the same $`H`$.

## Decisions

* `2027-01-01-formula-parsing-changes-treatment-factors-only`

## Checks

* `tests/testthat/test-scale-inclusion.R`
