<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint Gaussian innovations

Samples new random contributions and supplies Gaussian noise to prediction.

| | |
| --- | --- |
| Function | `.prediction_random()` in [R/predict.R](../../R/predict.R) |
| Refers to | [`.linked_effects()`](dot-linked_effects.md), [`.prediction_geometry()`](dot-prediction_geometry.md) |
| Referred to by | [`.linked_effects()`](dot-linked_effects.md), [`.prediction_geometry()`](dot-prediction_geometry.md), [`predict.brma()`](predict.brma.md) |
| Name also occurs in | `.conditional_effect_moments()`, `.known_block_effects()`, `.linked_effects()`, `.prediction_draws()` |

## Model and estimand of fresh Gaussian rows

Given a posterior draw and design, new independent blocks have laws
$`N(0,D_j M_j D_j)`$ with diagonal SD matrices $`D_j`$ and
$`M_j=\sum_l h_{jl}K_{jl}`$ from [`.prediction_geometry()`](dot-prediction_geometry.md).
The marginal contribution is their joint rowwise sum.

## Derivation

1. For a single kernel take $`\sqrt h`$ outside the draw. Otherwise
   take an orthonormal basis $`Q`$ of the column space of all rescaled
   $`K_{jl}`$ in each independent set of rows. Then
   $`M_j=Q(\sum_l h_{jl}Q^TK_{jl}Q)Q^T`$, and `.weighted_rows()` factors the
   inner matrix for all draws.
2. For `root` $`L`$ with $`L^TL=M`$, a row $`z`$ of independent standard
   normals gives $`\mathrm{Cov}((zL)^T)=L^TL`$. Use diagonal SDs,
   Cholesky or $`L=\Lambda_+^{1/2}Q_+^T`$ on the positive eigenspace.
   Multiply the result by `sd` and sum independent contributions.
3. The same construction draws sampling noise for a supplied `V_new`.
   Variance vectors give diagonal matrices, lists give block diagonals
   and a shared loading gives $`\mathrm{diag}(d)+ll^T`$. SEs are
   the square roots of its diagonal.

## What must not change

Preserve singular directions, repeated labels and cross-row dependence.
These draws never use the fitted effects. [`.linked_effects()`](dot-linked_effects.md) does.

## Decisions

None recorded

## Checks

* `tests/testthat/test-prediction-parity.R`
