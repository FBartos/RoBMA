<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The conditional latent moments

Computes block moments for [`.conditional_effect_moments()`](dot-conditional_effect_moments.md) and [`.reconstruct_selection()`](dot-reconstruct_selection.md).

| | |
| --- | --- |
| Function | `rm_mv_cond_moments()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`.conditional_effect_moments()`](dot-conditional_effect_moments.md), [`.reconstruct_selection()`](dot-reconstruct_selection.md) |
| Referred to by | [`rm_mv_block_score()`](rm_mv_block_score.md) |
| Name also occurs in | `.conditional_effect_moments()`, `.reconstruct_selection()`, `src/mv_postfit.cpp`, `src/paired.cpp` |

## Model and estimand of the conditional latent moments

At one draw the observed deviation `delta` is $`d=u+e`$, with
independent $`u\sim N(0,G)`$ and $`e\sim N(0,V)`$. Return row means
and variances of $`\mathrm{base}+u\mid d`$ for fitted effects.
In selection reconstruction, conditioning on the response and retained
sources cancels the publication factors. For fitted powered rows divide
only $`V_{ii}`$ by the case power, keeping $`G`$ fixed. Fresh responses
use the original sampling variance.

## Derivation

**Step 1.** Since $`\operatorname{Cov}(u,d)=G`$, the regression coefficient
`gain` is $`A=G(G+V)^{-1}`$. Use the block precision `Q` and
add `sh` $`=Ad`$ to `base`.

**Step 2.** The residual $`u-Ad=(I-A)u-Ae`$ is uncorrelated with $`d`$,
hence independent under joint normality. With `comp` $`B=I-A`$,
`GV` and `CG` give the row dot products for

```math
\operatorname{Var}(u_i\mid d)=(AVA^\top+BGB^\top)_{ii}=(G-AG)_{ii}.
```

## What must not change

Only the total covariance needs an inverse. Retain zero latent
variances and exclude fresh sampling noise.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-native-selection.R`
* `maths/checks/native-gaussian.wl`
