<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Sources and independent blocks of a selection model

Resolves which Gaussian variation enters the publication denominator for [`.selection_graph()`](dot-selection_graph.md).

| | |
| --- | --- |
| Function | `.selection_plan()` in [R/selection-plan.R](../../R/selection-plan.R) |
| Refers to | [`.observation_code()`](dot-observation_code.md), [`.selection_graph()`](dot-selection_graph.md) |
| Referred to by | [`.bias_plan()`](dot-bias_plan.md), [`.selection_graph()`](dot-selection_graph.md), [`.used_coefficients()`](dot-used_coefficients.md), [`prior_weightfunction()`](prior_weightfunction.md) |
| Name also occurs in | `.resolve()`, `.selection_for_prediction()` |

## Model and estimand of the candidate distribution

At fixed model parameters take independent centered Gaussian random
sources $`U_j\sim N(0,C_j)`$ and sampling vector $`e\sim N(0,V)`$.
Partition sources into retained $`R`$ and integrated $`I`$. Starting
from the location $`\eta`$ including any bias slope, the candidate is

```math
X\mid U_R,e_R\sim N\left(\eta+\sum_{j\in R}U_j+e_R,\ \sum_{j\in I} C_j+V_I\right).
```

Here $`(e_R,V_I)=(0,V)`$ when sampling is integrated and $`(e,0)`$
when conditioned. The denominator is the conditional expectation of
the product of eligible weights or of one best weight per publication.

## Derivation

1. Match `levels` to the declared roles. Unclustered variation is
   estimate-level. In a specialized cluster the kernels are the identity
   and shared membership matrix, with variance multipliers
   $`1-\rho,\rho`$. In multivariate models a one-to-one grouping
   identifies an estimate source. `owner` keeps every basis kernel
   of a source under the same role.
2. `ranks` maps common bins to local ranks. Best uses supplied
   publication identities, cluster labels or univariate singletons.
   Check that the absolute integrated kernels and integrated sampling
   covariance have no links across best groups.
3. Independent Gaussian subvectors factor when cross covariance is
   zero. Build `partition` from possible integrated links, all of
   `known` for the observed density and links within each best group.
   Retained random effects are fixed in this factorization. The simple
   independent product case can use [`.observation_code()`](dot-observation_code.md) directly.
4. For singular sampling covariance, positive semidefinite summands
   have $`\ker(A+B)=\ker A\cap\ker B`$ by their quadratic forms.
   The fixed-support check rescales nonzero kernels by positive constants
   and tests their sum with `known`. Fixed log-scale predictors enter
   as diagonal congruences. Parameter-dependent supports can defer this check.
5. For retained sources store membership, a group factor, a group and
   coefficient factor, or connected row blocks. `psd_chol_lower` factors
   a scaled matrix and restores the square root of the scale. These
   representations feed the same covariance to [`.selection_graph()`](dot-selection_graph.md).

## What must not change

Conditioning keeps the full source outside normalization. Publication identity is separate from dependence. Only independent product rows with integrated sampling admit non-unit powers.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-grouped.R`
* `tests/testthat/test-selection-cache.R`
* `tests/testthat/test-model-resolution.R`
