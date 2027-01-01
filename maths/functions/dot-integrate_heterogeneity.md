<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Evidence averaged over the heterogeneity SD

`.heterogeneity_grid()` partitions the prior support for quadrature.

| | |
| --- | --- |
| Function | `.integrate_heterogeneity()` in [R/evidence.R](../../R/evidence.R) |
| Refers to | [`.gaussian_evidence()`](dot-gaussian_evidence.md) |
| Referred to by | [`.gaussian_state_log_evidence()`](dot-gaussian_state_log_evidence.md) |
| Name also occurs in | `.gaussian_state_log_evidence()` |

## Model and estimand of the scale integral

Given the log coefficient integral $`\ell(t)`$ from [`.gaussian_evidence()`](dot-gaussian_evidence.md)
and proper SD law $`P`$, return $`\log\int e^{\ell(t)}\,dP(t)`$.
For a point at $`t_0`$, including zero, this is $`\ell(t_0)`$.

## Derivation

**Step 1.** For a density $`p`$, ask `BayesTools::bt_quantile()` for probabilities
0.001, 0.5 and 0.999 of `law`. Substitute $`t=ux`$ with median
`unit` $`u`$. `BayesTools::bt_log_density()` takes `law` and `tau`.
The log integrand including the Jacobian is

```math
k(x)=\ell(ux)+\log p(ux)+\log u.
```

**Step 2.** Split at prior and data scales. Expand distances from the median by
factors of four and subdivide finite positive gaps on a log scale.
Search near the highest finite pilot value for an additional cut.

**Step 3.** For `shift` $`a`$ near the peak, sum `integrate` results
$`I_j=\int_{x_j}^{x_{j+1}}\exp(k(x)-a)\,dx`$. Return
$`a+\log\sum_j I_j`$. Require positive finite `total` and summed
estimated absolute error at most $`10^{-6}`$ times `total`.

## What must not change

Include both tails. Pilot quantiles choose intervals, never prior limits.

## Decisions

None recorded

## Checks

`tests/testthat/test-evidence.R`
