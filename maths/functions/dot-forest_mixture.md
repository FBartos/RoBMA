<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Forest predictive density and output scale

Prepares a smoothed density for [`.chart_forest()`](dot-chart_forest.md) and maps it to display units.

| | |
| --- | --- |
| Function | `.forest_mixture()` in [R/plots-forest.R](../../R/plots-forest.R) |
| Refers to | [`.chart_forest()`](dot-chart_forest.md) |
| Referred to by | [`.chart_forest()`](dot-chart_forest.md) |
| Name also occurs in | `.chart_forest()` |

## Model and estimand of the forest density

Draw $`d`$ predicts $`Y\sim N(\mu_d,\tau_d^2)`$ including point laws.
The display is the density of $`Y+hZ`$, with independent $`Z\sim N(0,1)`$.
Numerical interval limits belong to $`Y`$.

## Derivation

**Step 1.** Total variance gives `sd` squared as
$`\overline{\tau^2}+\overline{(\mu-\bar\mu)^2}`$. For positive
interquartile range use $`h=0.9\min(\mathrm{sd},\mathrm{IQR}/1.34)n^{-1/5}`$.
Otherwise use `sd` alone in place of the minimum. Zero total spread
gives no density.

**Step 2.** Convolution adds $`h^2`$ to each variance. For `spread` $`s_d`$ this gives

```math
f(x)=n^{-1}\sum_d\phi((x-\mu_d)/s_d)/s_d,\qquad F(x)=n^{-1}\sum_d\Phi((x-\mu_d)/s_d).
```

Refine intervals where trapezoid area differs from the CDF increment.

**Step 3.** For $`u=g(x)`$ preserve $`f_U(u)\,du=f(x)\,dx`$. Divide by `jac`,
respectively $`1,u,1-u^2,u(1-u),\phi(x)`$ for identity,
exponential, hyperbolic tangent, logistic and normal CDF.

## What must not change

Keep both the unsmoothed endpoints and the density Jacobian. A label
map changes neither. An arbitrary callback has no supplied Jacobian.

## Decisions

None recorded

## Checks

* `tests/testthat/test-plots.R`
* `tests/testthat/test-plotting-core-migration.R`
