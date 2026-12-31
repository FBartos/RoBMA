<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior changes after deleting one estimate

Provides standardized changes for `.dfbetas_table()` and `.dffits_value()`,
and the vector shift for [`.cook_value()`](dot-cook_value.md).

| | |
| --- | --- |
| Function | `.deletion_moments()` in [R/influence.R](../../R/influence.R) |
| Refers to | [`.cook_value()`](dot-cook_value.md), [`.psis_result()`](dot-psis_result.md) |
| Referred to by | [`.cook_value()`](dot-cook_value.md), [`influence.brma()`](influence.brma.md) |
| Name also occurs in | `.dfbetas_table()`, `.location_moments()` |

## Model and estimand of deleted means and standardized shifts

Draws `X` represent the full posterior of quantities $`x_j`$.
For deletion $`i`$ let $`w_s`$ be column $`i`$ of normalized PSIS weights
from [`.psis_result()`](dot-psis_result.md). Estimate $`E_{-i}x_j`$ and
$`(E x_j-E_{-i}x_j)/\sqrt{\mathrm{Var}_{-i}(x_j)}`$.
DFBETAS uses coefficient or random-effect draws. DFFITS uses the
matching entry $`j=i`$ of fitted fixed locations including bias shifts.

## Derivation

**Step 1.** Center each column at its full mean $`c`$ and divide by its maximum
absolute deviation $`r`$ (one if constant), giving `Z`.

**Step 2.** With `deleted` $`d=\sum_s w_s Z_s`$, the original mean estimate is
$`c+rd`$ and the rescaled full minus deleted change `delta` is $`-d`$.

**Step 3.** Expanding the weighted second central moment gives

```math
\sum_s w_s(Z_s-d)^2=\sum_s w_s Z_s^2-d^2(2-\sum_s w_s).
```

Take the nonnegative square root for `sd`. The common scale
cancels from `delta` divided by `sd`.

## What must not change

Zero deleted SD leaves the ratio undefined. Use posterior probability
weights without a sample variance correction.

## Decisions

None recorded

## Checks

* `tests/testthat/test-influence.R`
* `tests/testthat/test-maths-likelihood.R`
