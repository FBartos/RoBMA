<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian graph with vector selection

Writes the observation graph, using [`.selection_plan()`](dot-selection_plan.md) and [`.selection_latent()`](dot-selection_latent.md).

| | |
| --- | --- |
| Function | `.selection_graph()` in [R/selection-plan.R](../../R/selection-plan.R) |
| Refers to | [`.observation_code()`](dot-observation_code.md), [`.selection_latent()`](dot-selection_latent.md), [`.selection_plan()`](dot-selection_plan.md), [`rm::sel::Event::evaluate()`](rm__sel__Event__evaluate.md) |
| Referred to by | [`.bias_code()`](dot-bias_code.md), [`.compile()`](dot-compile.md), [`.dense_selection_exchange()`](dot-dense_selection_exchange.md), [`.selection_latent()`](dot-selection_latent.md), [`.selection_plan()`](dot-selection_plan.md), [`.selection_repetitions()`](dot-selection_repetitions.md), [`ApplyChol::evaluate()`](ApplyChol__evaluate.md), [`BlockChol::evaluate()`](BlockChol__evaluate.md), [`BlockCov::evaluate()`](BlockCov__evaluate.md), [`Selected::logDensity()`](Selected__logDensity.md), [`SelectedRepetitions::logDensity()`](SelectedRepetitions__logDensity.md), [`UniSelected::logDensity()`](UniSelected__logDensity.md) |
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

For publication weight $`H`$, let $`Z(a,C)=E_{X\sim N(a,C)}[H(X)]`$.
Integrating sampling error gives density $`\varphi_S(y-m)H(y)/Z(m,S)`$.
Retaining it gives the factor $`\varphi_S(y-m)H(y)/Z(m+e,K)`$ at the
supplied auxiliary normals. The marginal density averages this factor
over the unselected law of $`e\mid y`$ from [`Event::evaluate()`](rm__sel__Event__evaluate.md).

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

**Step 2.** For other retained blocks map standard normals through the square root
of the weighted kernel sum (scalar for one row, otherwise `rmchol`
and `rmapply`).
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
Use `drmunisel` with signed data, location and row powers, or `dnorm`
for unit powers when all rows are exempt or there is only one bin.

**Step 4.** For vectors `drmselected` uses $`S`$ in both density and normalizer
(`V` directly if no random effects are integrated). With sampling
retained, `drmconditioned` also receives `V`, `inner` and the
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
* `tests/testthat/test-maths-selection-graph.R`
