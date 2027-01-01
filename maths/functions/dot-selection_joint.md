<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint likelihood of selected Gaussian blocks

Used by `.joint_log_lik()`. `.selection_log_norm()` also exposes the log masses by block.

| | |
| --- | --- |
| Function | `.selection_joint()` in [R/selection-evaluate.R](../../R/selection-evaluate.R) |
| Refers to | [`.selection_frame()`](dot-selection_frame.md), [`.selection_repetitions()`](dot-selection_repetitions.md), [`rm::reconstruct_sampling_block_batch()`](rm__reconstruct_sampling_block_batch.md) |
| Referred to by | [`.normal_log_rows()`](dot-normal_log_rows.md), [`.selection_repetitions()`](dot-selection_repetitions.md), [`.target_log_lik()`](dot-target_log_lik.md), [`rm::reconstruct_sampling_block_batch()`](rm__reconstruct_sampling_block_batch.md) |
| Name also occurs in | `.target_log_lik()` |

## Model and estimand of the joint selected likelihood

At a fixed draw let $`\mu`$ include the retained random effects.
Before publication $`Y=\mu+u+e`$ with independent $`u\sim N(0,G)`$
and $`e\sim N(0,V)`$. Write $`W`$ for the product of eligible bin
weights, or the product of weights at the smallest eligible p-value
in each publication. Empty events and ordinary branches have weight one.
With sampling integrated, the density for a block is

```math
p(y)=\phi_M(y-\mu)W(y)/A(\mu,M),\quad M=G+V,\quad A(c,K)=E_{X\sim N(c,K)} W(X).
```

With sampling conditioned, tilt the law given $`e`$ by
$`W(Y)/A(\mu+e,G)`$ and keep the Gaussian error prior. The target here
is the joint log likelihood contribution at the supplied auxiliary draw.

## Derivation

**Step 1.** [`.selection_frame()`](dot-selection_frame.md) supplies `mean` and `total`. `.selection_eval_block()`
assembles each block, its original SEs, branch ranks and observed bins.
For $`k`$ rows and $`r=y-\mu`$, the Gaussian term is

```math
\log\phi_M(r)=-[k\log(2\pi)+\log|M|+r^\top M^{-1}r]/2.
```

**Step 2.** For conditioned sampling factor the Gaussian base into the marginal
law of $`Y`$ and the conditional error law given $`Y`$. Represent
the latter by standard innovations `eps` as in [`reconstruct_sampling_block_batch()`](rm__reconstruct_sampling_block_batch.md).
In these coordinates the Gaussian innovation prior is outside the score.
The likelihood relative to that prior is

```math
\phi_M(r)W(y)/A(\mu+e^*(y,\mathrm{eps}),G).
```

Integrating over the innovations averages the reciprocal normalizer.
A deterministic candidate coordinate retains the exact observed bin.

**Step 3.** `rm_selection_eval_block()` evaluates the log density or just
$`\log A`$ at the supplied candidate law. `.selection_log_norm()`
leaves inactive draws at zero. Sum block log densities over `parts`,
applying the observation power to the entire normalized log density
for an independently weighted singleton. If the draws contain its estimate-level
effect, the power is one, and [`.selection_repetitions()`](dot-selection_repetitions.md) adds
$`(w_i-1)\log L_i`$ for the repetitions with this effect integrated out.

## What must not change

Keep the marginal Gaussian density with covariance $`G+V`$ even
when selection conditions on the error. A joint score generally differs
from a sum of estimate deletion scores.

## Decisions

None recorded

## Checks

`tests/testthat/test-selection-cache.R`, `tests/testthat/test-restored-abilities.R` and `tests/testthat/test-maths-reconstruction.R`.
