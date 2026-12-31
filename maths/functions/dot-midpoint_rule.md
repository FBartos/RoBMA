<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integration over the midpoint prior

Builds the grid used by `.midpoint_grid()` for [`.pair_marginal()`](dot-pair_marginal.md).

| | |
| --- | --- |
| Function | `.midpoint_rule()` in [R/paired.R](../../R/paired.R) |
| Refers to | [`.pair_marginal()`](dot-pair_marginal.md) |
| Referred to by | none |
| Name also occurs in | `.cluster_prior_average()` |

## Model and estimand of the midpoint average

For a shared midpoint $`M`$ with normalized prior CDF $`F`$ and powered pair
likelihood $`L`$ integrated over its normal deviation, the score is
$`\log E_F[L(M)]`$. The probability transform gives

```math
E_F[L(M)]=\int_0^1 L(F^{-1}(u))\,du.
```

## Derivation

**Step 1.** `current` is the Legendre polynomial $`P_n`$ from the three-term recurrence.
Newton steps `change` locate its roots $`x_j`$ using

```math
P'_n(x)=n[P_{n-1}(x)-xP_n(x)]/(1-x^2).
```

Mapping $`[-1,1]`$ to $`[0,1]`$ halves each Gauss weight, giving

```math
u_j=(1+x_j)/2,\qquad w_j=1/[(1-x_j^2)P'_n(x_j)^2].
```

**Step 2.** Only gamma, lognormal and inverse-gamma priors retry unresolved
integrals with $`v=\sin^2(\pi u/2)`$ and weights multiplied by
$`dv/du=(\pi/2)\sin(\pi u)`$. `BayesTools::bt_quantile()` gets
`law` and the resulting probabilities. Binomial nodes then take the
logit for evaluation. Both transformations after quadrature simply
evaluate the integrand at the mapped point.

**Step 3.** `.midpoint_average()` accumulates $`\log\sum_j w_j L(M_j)`$ in log space.
`.midpoint_grid()` requires two successive absolute log changes at most
$`10^{-6}`$ per draw and estimate, or reports failure.

## What must not change

The quantiles already include truncation. Never multiply by a second prior density.

## Decisions

None recorded

## Checks

* `tests/testthat/test-midpoint-grid.R`
