<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior of a contrast with one stochastic multiplier

Handles supported contribution rows in [`.linear_prior()`](dot-linear_prior.md).

| | |
| --- | --- |
| Function | `.dynamic_prior()` in [R/prior-projection.R](../../R/prior-projection.R) |
| Refers to | [`.integrated_values()`](dot-integrated_values.md), [`.linear_prior()`](dot-linear_prior.md) |
| Referred to by | [`.linear_prior()`](dot-linear_prior.md) |
| Name also occurs in | `.linear_prior()` |

## Model and estimand of a product in a linear predictor

For independent normal or fixed coefficients and one independent source
$`S`$, the target is $`Y=A+SB`$, where $`B`$ sums the weighted
coefficients using the source and $`A`$ sums the others.

## Derivation

**Step 1.** For each disjoint set `moments` computes $`\mu=\sum_j w_j\mu_j`$
and $`v=\sum_j w_j^2\sigma_j^2`$, assigning zero variance to points.

**Step 2.** Given the source, independence gives

```math
Y\mid S=s\sim N(\mu_A+s\mu_B,v_A+s^2v_B).
```

Use these `centers` and SDs at the source nodes with a standard normal
base in [`.integrated_values()`](dot-integrated_values.md). If both sums are constant use the
affine source law or a point when $`\mu_B=0`$.

**Step 3.** For fixed $`A`$, nondegenerate normal $`B`$ and atom-free
$`S`$, the scale Jacobian gives $`f_Y(A)=f_B(0)E[1/|S|]`$.
The finite node sum can miss a pole at $`A`$ when this moment
diverges and distort nearby densities.

## What must not change

Use the same source value throughout the row. A source also entering as
a coefficient, multiple sources or gated products require a different joint law.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-prior-variance.R`
