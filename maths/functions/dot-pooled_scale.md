<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Total SD at the pooled random design

Supplies the predictive SD for [`pooled_effect.brma()`](pooled_effect.brma.md) and total pooled heterogeneity.

| | |
| --- | --- |
| Function | `.pooled_scale()` in [R/estimates.R](../../R/estimates.R) |
| Refers to | [`pooled_effect.brma()`](pooled_effect.brma.md) |
| Referred to by | [`.tau_draws()`](dot-tau_draws.md), [`pooled_effect.brma()`](pooled_effect.brma.md), [`pooled_heterogeneity.brma()`](pooled_heterogeneity.brma.md), [`predict.brma()`](predict.brma.md) |
| Name also occurs in | `.prediction_draws()`, `pooled_effect.brma()`, `pooled_heterogeneity.brma()`, `predict.brma()` |

## Model and estimand of the pooled random design

At a posterior draw write the independent random blocks as
$`u_{ij}=t_{ij}z_{ij}^{T}b_j`$, $`b_j\sim N(0,G_j)`$ for a unit group.
The pooled target is the SD of $`\sum_j\bar t_j\bar z_j^Tb_j`$,
using separate arithmetic averages over the retained rows. For an
ordinary random intercept it is the mean of the row SDs.

## Derivation

**Step 1.** For component reports `.sd_components()` combines the block variances
within each requested group before taking its square root. A shared
scale contributes its square times the group's summed variance share.

**Step 2.** For the total, `scale` averages each block's SD source and `q` averages
the columns of `plan`'s design. Independence adds the variances.

```math
t_*^2=\sum_j\bar t_j^2\sum_{i\le k}(1+1\{i\ne k\})q_{ji}q_{jk}G_{j,ik}.
```

**Step 3.** `shape` holds the unique covariance weights including any allocation.
Multiply each once by the scale squared and the indicated design product,
then take the square root of the row sum. An intercept has $`q=1`$.

## What must not change

Include both cross terms. Observed group covariance diagonals apply to
row predictions only. A centered slope can have zero pooled variance.

## Decisions

`2026-10-25-pooled-heterogeneity-is-the-mean-sd`

## Checks

* `tests/testthat/test-estimates.R`
