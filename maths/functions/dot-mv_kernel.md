<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Covariance basis and its coefficients

Pair the fitting expressions with the draw evaluators `.mv_weights()` and `.mv_shares()`.

| | |
| --- | --- |
| Function | `.mv_kernel()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.component_scales()`](dot-component_scales.md) |
| Referred to by | none |
| Name also occurs in | `.resolve()` |

## Model and estimand of the random covariance basis

For fixed kernels $`K_j`$ and parameter-dependent coefficients
$`a_j`$, the unscaled covariance shape is $`\sum_j a_j K_j`$.
A block variance share can contribute to several kernels.

## Derivation

1. With component scales, a kernel with shape coefficient $`a`$, block
   share $`q`$ and root SDs $`d_i`$ contributes $`qa d_i d_l K_{il}`$.
   The graph uses $`qa`$ with root SDs. In R, `.mv_weights()` returns
   $`a`$ and [`.component_scales()`](dot-component_scales.md) supplies $`\sqrt q\,d_i`$ on each axis.
2. For a compiled structure pass it to `BayesTools::bt_covariance_code()`
   and pass the same structure and draws to `BayesTools::bt_covariance_at()`
   for the corresponding weights.
3. Ordinary one-block weight is one. Two blocks have shares
   $`1-\rho,\rho`$, multiplied by their switches when present.
   No kernels means zero added covariance.

## What must not change

Retain the declared kernel order and zero shares. Expanded coefficients
can encode cross-covariances and need not be probabilities.

## Decisions

None recorded

## Checks

`tests/testthat/test-component-scale.R` and `tests/testthat/test-mv-fastpaths.R`
