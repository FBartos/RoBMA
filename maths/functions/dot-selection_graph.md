<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian graph with vector selection

Writes the observation graph, using [`.selection_plan()`](dot-selection_plan.md) and [`.selection_latent()`](dot-selection_latent.md).

| | |
| --- | --- |
| Function | `.selection_graph()` in [R/selection-plan.R](../../R/selection-plan.R) |
| Refers to | [`.observation_code()`](dot-observation_code.md), [`.selection_latent()`](dot-selection_latent.md), [`.selection_plan()`](dot-selection_plan.md), [`rm::sel::Event::evaluate()`](rm__sel__Event__evaluate.md) |
| Referred to by | [`.bias_code()`](dot-bias_code.md), [`.selection_latent()`](dot-selection_latent.md), [`.selection_plan()`](dot-selection_plan.md) |
| Name also occurs in | `.compile()` |

## Model and estimand of the conditional block likelihood

Let $`B_q`$ be covariance basis matrices with coefficients $`a_q`$
and diagonal row SD matrices $`D_q`$ from the owning scales. For
independent Gaussian sources, retained effects contribute to the mean
$`m`$ and integrated random effects to $`K`$. With sampling
covariance $`V`$ the unselected outcome has law

```math
Y\mid U_R\sim N(m,S),\qquad S=V+K,\qquad K=\sum_{q\in I}a_qD_q B_qD_q.
```

Publication multiplies its density by $`H(y)/E[H(X)]`$, with the
denominator conditional on retained sources. When sampling is retained
use the joint error and outcome construction of [`Event::evaluate()`](rm__sel__Event__evaluate.md).

## Derivation

**Step 1.** `shape` stores $`a_q`$. For a membership source use
$`D_{ii}\sqrt{a_q}z_{g(i)}`$. For dependent groups replace
$`z`$ by $`L_G z`$ with $`L_GL_G^\top=G`$ the group kernel.
For random coefficients use independent standard normal entries
of $`A`$ and set `contextBG` to $`L_G A L_C^\top`$, where
$`L_C L_C^\top=C=\sum_q a_q E_q`$ in the coefficient basis.
Taking row design products gives covariance before SD scaling

```math
\operatorname{Cov}(U_i,U_k)=G_{g(i),g(k)} Z_i C Z_k^\top.
```

**Step 2.** For general retained blocks `rmchol` factors the weighted sum of
row kernels and `rmapply` maps standard normals through the factor.
Multiply by the owning spread and add each retained effect to `eta`.
Add the gated PET or PEESE shift of [`.observation_code()`](dot-observation_code.md) to form
`selectedMean`. These are forward draws with standard normal priors.

**Step 3.** `inside` holds the integrated coefficients. `rmblockcov` or explicit
`inner` and `M` entries implement

```math
S_{ik}=V_{ik}+\sum_{q\in I}D_{q,ii}D_{q,kk}a_q B_{q,ik}.
```

For independent product rows with sampling integrated, `prec` is
$`1/S_{ii}`$. Dividing a small kernel by a positive scale and
multiplying its SD by the square root preserves that product.
Use `drmunisel` with signed data and location and the row powers.

**Step 4.** Otherwise `drmselected` uses `M` in both Gaussian density and
normalizer. `drmconditioned` also receives `V`, `inner` and the
two innovation vectors for a denominator with mean $`m+e`$ and
covariance $`K`$. Pass branch weights and ranks, zero regions for
exemptions and publication labels when best spans multiple groups.

## What must not change

Keep all rows in the base density. Apply each SD to both covariance axes. Separate observed covariance from candidate covariance even for diagonal sampling errors.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-grouped.R`
* `tests/testthat/test-selection-cache.R`
* `tests/testthat/test-mv-fastpaths.R`
