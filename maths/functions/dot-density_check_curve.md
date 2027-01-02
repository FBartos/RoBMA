<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Precision of a posterior density curve

Checks the ordinate estimates over the displayed grid.

| | |
| --- | --- |
| Function | `.density_check_curve()` in [R/density-evaluate.R](../../R/density-evaluate.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.ordinate_result()` |

## Model and estimand of curve precision

For estimated continuous posterior heights $`d_j`$ and relative
errors $`r_j`$, measure absolute Monte Carlo error relative to
the peak. The bulk covers the empirical fifth through 95th percentiles
of the continuous draws `x` on the displayed coordinate.

## Derivation

1. Multiply relative error by height to recover absolute error.
   Divide by $`\max_j d_j`$, giving `errors` and, separately,
   `sample_errors` for row subsampling. Reject either at or above
   $`0.25`$ anywhere. Require finite heights, nonempty bulk, valid
   bulk status and stability and quadrature checks across the grid.
2. For `n` evaluated rows require bulk relative error below $`0.25`$,
   effective count at least $`\min(50,\max(4,n/4))`$ and largest
   contribution share below $`0.25`$. Multiple observed event
   patterns require at least 300 rows.
3. Warn below 500 rows, at bulk error or largest share of at least
   $`0.10`$, or below effective count $`\min(100,\max(20,n/2))`$.

## What must not change

The peak rescales errors only. A tail point with tiny density can
have large relative error and small absolute error.

## Decisions

None recorded

## Checks

`tests/testthat/test-density.R` and `tests/testthat/test-marginal-method.R`.
