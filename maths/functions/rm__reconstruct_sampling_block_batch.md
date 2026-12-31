<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reconstructing the sampling error in a selected block

Used by [`.selection_frame()`](dot-selection_frame.md) to evaluate publication probabilities at retained errors.

| | |
| --- | --- |
| Function | `rm::reconstruct_sampling_block_batch()` in [src/rm_selection_batch.h](../../src/rm_selection_batch.h) |
| Refers to | [`.selection_frame()`](dot-selection_frame.md), [`.selection_joint()`](dot-selection_joint.md) |
| Referred to by | [`.selection_frame()`](dot-selection_frame.md), [`.selection_joint()`](dot-selection_joint.md) |
| Name also occurs in | `src/rm_selection_batch.h`, `src/selection_r.cpp` |

## Model and estimand of the Gaussian sampling context

Before selection, $`Y=\mu+e+u`$ with independent $`e\sim N(0,V)`$
and $`u\sim N(0,G)`$. For a fresh context draw the error from its
population law. For observed data reconstruct the Gaussian conditional
$`e|Y=y`$ from the supplied innovations. The selection adjustment enters
the likelihood in [`.selection_joint()`](dot-selection_joint.md).

## Derivation

**Step 1.** For each draw construct $`G=\sum_j w_j D_j K_j D_j`$, where
`G_root_index` selects the diagonal scales $`D_j`$. Use BayesTools
`bt::cholesky_lower()` on $`V,G`$ with singular support allowed.
Multiply the factors by the two innovation vectors for independent
$`e_0,u_0`$. Fresh errors use only $`e_0`$.

**Step 2.** Write $`M=V+G`$, $`B=VM^{-1}`$. Since
$`\mathrm{Cov}(e_0-B(e_0+u_0),e_0+u_0)=V-BM=0`$,
this Gaussian residual is independent of the sum. Replace the sum by
$`y-\mu`$ to obtain the conditional draw

```math
e^*=e_0+V M^{-1}(y-\mu-e_0-u_0)\sim N(B(y-\mu),V-BV).
```

**Step 3.** Factor `VG` with `bt::cholesky_lower()` requiring positive definiteness.
Two triangular solves put $`M^{-1}(y-\mu-e_0-u_0)`$ in `rhs`.
Add the correction and set the candidate to $`\mu+e^*`$.
Where $`G_{ii}=0`$, the candidate equals $`y_i`$ exactly.

## What must not change

Keep full sampling correlations. The two independent innovations describe the Gaussian base even when their fitted values carry information about publication.

## Decisions

None recorded

## Checks

`maths/checks/selection-conditioning.wl`, `tests/testthat/test-maths-reconstruction.R`
and `tests/testthat/test-maths-reconstruction-coordinates.R`.
