<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional Gaussian innovation

Updates integrated effects for prediction and selection reconstruction.

| | |
| --- | --- |
| Function | `.gaussian_update()` in [R/predict.R](../../R/predict.R) |
| Refers to | [`.mv_random_shifts()`](dot-mv_random_shifts.md) |
| Referred to by | [`.conditional_effect_moments()`](dot-conditional_effect_moments.md), [`.reconstruct_selection()`](dot-reconstruct_selection.md) |
| Name also occurs in | `.conditional_effect_moments()`, `.reconstruct_selection()`, `.selection_cluster()` |

## Model and estimand of conditional Gaussian effects

Let $`r=u+e`$, $`u\sim N(0,G)`$ and $`e\sim N(0,V)`$ independently.
Return the mean and marginal variances of $`u\mid r`$, or a joint draw.

## Derivation

**Step 1.** Put $`A=G(G+V)^{-1}`$ (`gain`). The innovation $`u-Ar`$ has
covariance $`G-A(G+V)=0`$ with $`r`$, hence is independent of it.
Its covariance is

```math
C=(I-A)G(I-A)^T+AVA^T=G-AG.
```

**Step 2.** Use `shift` $`Ar`$ and compute the diagonal by rowwise inner products.
For simulation add $`(I-A)u'-Ae'`$ from fresh independent draws.
The remaining variance is then zero.

**Step 3.** For diagonal $`G`$ and $`V=\mathrm{diag}(d)+ll^T`$, condition first
on the common standard normal error. With $`M_i=G_{ii}+d_i`$,
its posterior precision is `information` $`q=1+\sum_i l_i^2/M_i`$.
At fixed common error the scalar gain is $`k_i=G_{ii}/M_i`$ and
conditional variance $`k_i d_i`$. Integrating that error adds
$`ss^T`$ with `shared` $`s_i=k_i l_i/\sqrt q`$. A common sign reversal
of this centered innovation preserves its joint law. The mean uses
the same solve as [`.mv_random_shifts()`](dot-mv_random_shifts.md).

## What must not change

A single shared innovation per draw preserves conditional correlation.
Keep both covariance terms even when one is small.

## Decisions

None recorded

## Checks

* `maths/checks/prediction.wl`
* `tests/testthat/test-maths-prediction.R`
* `tests/testthat/test-prediction-parity.R`
