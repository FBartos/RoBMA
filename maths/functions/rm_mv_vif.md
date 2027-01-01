<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Draw-specific generalized variance inflation

Computes the determinant ratio for each term in the GLS design.

| | |
| --- | --- |
| Function | `rm_mv_vif()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`.vif_draws()`](dot-vif_draws.md), [`rm_mv_gls_geometry()`](rm_mv_gls_geometry.md) |
| Referred to by | [`.vif_draws()`](dot-vif_draws.md) |
| Name also occurs in | `.vif_draws()`, `src/mv_postfit.cpp`, `src/paired.cpp` |

## Model and estimand of draw-specific generalized variance inflation

Given the fitting covariance $`M`$ from `.marginal_inputs()` as in
[`rm_mv_gls_geometry()`](rm_mv_gls_geometry.md) and the design for this model member,
whiten the selected term to $`T`$. For the whitened intercept span
$`I`$ and all other columns' span $`N`$, let $`\Pi_B`$ project
onto span $`B`$. [`.vif_draws()`](dot-vif_draws.md) requests
$`|G_I|/|G_N|`$, where $`G_B=T^\top(1-\Pi_B)T`$.

## Derivation

1. Solve $`LZ=X`$ with $`LL^\top=M`$. Projecting out the nuisance
   columns leaves information $`G_B`$ for the term. Inversion gives
   the determinant ratio for its coefficient covariance.
2. Put the nuisance columns first in `A`. Householder QR in
   `log_residual_volume()` gives the log volume of the residual term as
   the sum of log diagonal magnitudes from `first` onward. Its double
   is $`\log|G_B|`$ because the residual Gram matrix is a triangular
   cross-product.
3. Return $`\exp(2(\mathrm{own}-\mathrm{rest}))`$ per draw and term.

## What must not change

Use the supplied column plan. The caller handles aliased terms,
adjusted roots and posterior averaging separately.

## Decisions

None recorded

## Checks

* `tests/testthat/test-influence.R`
