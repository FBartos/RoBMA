<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint Gaussian projection of random blocks

Supplies block contributions for [`.blup_draws()`](dot-blup_draws.md) and [`.effect_draws()`](dot-effect_draws.md).

| | |
| --- | --- |
| Function | `.mv_random_shifts()` in [R/estimates.R](../../R/estimates.R) |
| Refers to | [`.blup_draws()`](dot-blup_draws.md), [`.effect_draws()`](dot-effect_draws.md) |
| Referred to by | [`.blup_draws()`](dot-blup_draws.md), [`.effect_draws()`](dot-effect_draws.md), [`.gaussian_update()`](dot-gaussian_update.md), [`.reconstruct_selection()`](dot-reconstruct_selection.md) |
| Name also occurs in | `.blup_draws()`, `.effect_draws()` |

## Model and estimand of multivariate conditional means

At one draw $`y=m+\sum_j u_j+e`$ with independent centered Gaussian
vectors of covariances $`C_j`$ and $`V`$. The target is $`E(u_j\mid y)`$.

## Derivation

**Step 1.** Write $`M=V+\sum C_j`$ and $`r=y-m`$ (`delta`). The residual
$`u_j-C_jM^{-1}r`$ has covariance $`C_j-C_jM^{-1}M=0`$ with $`r`$.
Joint normality gives the shift $`C_jM^{-1}r`$.

**Step 2.** Solve $`Mx=r`$ on each connected set. For one row divide by its
variance. For two, with diagonals $`v,u`$ and covariance $`b`$, use

```math
x=(u v-b^2)^{-1}(u r_1-b r_2,\ v r_2-b r_1)^T.
```

Larger blocks pass the same system to `C_rm_mv_block_score`.

**Step 3.** For $`M=D+ll^T`$ with diagonal `noise`, substitute
$`x=D^{-1}(r-lc)`$ into $`c=l^Tx`$ to obtain `center`
$`c=l^TD^{-1}r/(1+l^TD^{-1}l)`$. Here only the diagonal random
kernel times `tau` squared belongs to the shift.

**Step 4.** Otherwise for each kernel `shape` with weight $`h`$ add
$`h\,\mathrm{diag}(t)\,\mathrm{shape}\,\mathrm{diag}(t)x`$
to its owner's result, using that owner's `sd` on both sides.

**Step 5.** With `simulate`, draw $`u'_j\sim N(0,C_j)`$ and $`e'\sim N(0,V)`$ and return
$`u'_j+C_jM^{-1}(r-\sum_k u'_k-e')`$. The error $`u'_j-C_jM^{-1}(\sum_k u'_k+e')`$
is independent of $`r`$ and has the joint conditional covariance
$`1(j=k)C_j-C_jM^{-1}C_k`$ of the blocks.

## What must not change

Use the full sampling covariance in every solve. Only random covariance
enters the numerator.

## Decisions

2026-12-31-full-uncertainty-of-random-effects

## Checks

* `tests/testthat/test-maths-prediction.R`
* `maths/checks/prediction.wl`
* `tests/testthat/test-estimates.R`
