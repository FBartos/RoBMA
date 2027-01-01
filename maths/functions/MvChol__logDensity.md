<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The factored JAGS likelihood

Scores one observation vector given the factor from [`BlockCovChol::evaluate()`](BlockCovChol__evaluate.md).

| | |
| --- | --- |
| Function | `MvChol::logDensity()` in [src/selection_jags.cpp](../../src/selection_jags.cpp) |
| Refers to | [`BlockCovChol::evaluate()`](BlockCovChol__evaluate.md) |
| Referred to by | [`BlockCovChol::evaluate()`](BlockCovChol__evaluate.md) |
| Name also occurs in | `src/mv_postfit.cpp`, `src/selection_jags.cpp` |

## Model and estimand of the factored JAGS likelihood

`drmmvchol` returns the joint log density of $`x\sim N(\mu,LL^\top)`$
at fixed `mean` and packed lower factor `L`.

## Derivation

**Step 1.** Solve $`Lu=x-\mu`$ by subtracting previous products from `v`
then dividing by `lii`. This gives independent standard normals.

**Step 2.** The absolute Jacobian is $`\prod_i L_{ii}^{-1}`$. Thus `logdet`
and `quad` give

```math
\ell=-\tfrac12[m\log(2\pi)+2\sum_i\log L_{ii}+\sum_i u_i^2].
```

## What must not change

`L` factors the covariance. Keep the log determinant even on a location update.

## Decisions

None recorded

## Checks

* `tests/testthat/test-mv-fastpaths.R`
