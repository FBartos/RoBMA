<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Normal order-statistic reference

Computes QQ points and envelopes for `qqnorm.brma()`.

| | |
| --- | --- |
| Function | `.chart_qq()` in [R/plots-radial.R](../../R/plots-radial.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.chart_prepare()` |

## Model and estimand of residual quantiles

Compare sorted residual scores with the order statistics of $`k`$
independent standard normals. Use deletion scores from `rstudent`
or standardized residuals at the specified depth from `rstandard`.
This reference does not assert independence of fitted residuals.

## Derivation

1. Omit undefined exactly fitted standardized residuals and sort with
   their row identities. Use $`\Phi^{-1}(p_i)`$ for `x` with `ppoints`
   $`p_i=(i-a)/(k+1-2a)`$, $`a=3/8`$ for $`k\le10`$ and $`1/2`$ otherwise.
2. Under the reference $`\Phi(Z)`$ is uniform. At least $`i`$ out of
   $`k`$ uniforms are below $`u`$ with probability
   $`\sum_{j=i}^k {k\choose j}u^j(1-u)^{k-j}`$, the
   $`\mathrm{Beta}(i,k+1-i)`$ CDF. Map its lower quantile through
   the inverse normal CDF. Bonferroni divides `tail` by $`k`$.
3. Optionally smooth `lower` for at least four points. Symmetry gives
   the upper curve by reversing and negating the lower one.

## What must not change

The reference is analytic. `reps` does not set a simulation budget.

## Decisions

None recorded

## Checks

* `tests/testthat/test-plots.R`
