<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gated slopes and publication weights

Writes the bias part of the JAGS graph for [`.observation_code()`](dot-observation_code.md) and [`.selection_graph()`](dot-selection_graph.md).

| | |
| --- | --- |
| Function | `.bias_code()` in [R/bias.R](../../R/bias.R) |
| Refers to | [`.nested_graph()`](dot-nested_graph.md), [`.observation_code()`](dot-observation_code.md), [`.selection_graph()`](dot-selection_graph.md), [`wf_cumulative()`](wf_cumulative.md) |
| Referred to by | [`.bias_plan()`](dot-bias_plan.md), [`.nested_graph()`](dot-nested_graph.md), [`prior_PEESE()`](prior_PEESE.md), [`prior_PET()`](prior_PET.md), [`wf_cumulative()`](wf_cumulative.md), [`wf_fixed()`](wf_fixed.md), [`wf_independent()`](wf_independent.md) |
| Name also occurs in | `.fit_request()` |

## Model and estimand of the active bias parameters

For categorical branch $`B`$ with probabilities `plan$prior` and
branch-specific slope and weight laws, the active slope of type $`t`$
and common-bin weight at $`k`$ are

```math
\beta_t=\sum_{j:\mathrm{kind}_j=t}\mathbf1_{B=j}\beta_j,\qquad w_k=\omega_{B,\mathrm{map}_B(k)}.
```

Non-selection branches supply unit weights.

## Derivation

**Step 1.** Use `dcat` or fix `branch` for a singleton. BayesTools
`bt_law_jags()` receives each slope law and node. Multiply the
resulting node by the branch indicator and sum within type.

**Step 2.** For selection, index fixed values or independent draws from
`bt_law_jags()` by `plan$map`, exponentiating log weights.
For [`wf_cumulative()`](wf_cumulative.md) take tail sums of `part` from `ddirch`
or the equivalent pair from [`.nested_graph()`](dot-nested_graph.md).

**Step 3.** For small concentrations monitor the log odds of each remaining
fraction from the cells themselves

```math
\log\frac{\omega_{i+1}/\omega_i}{1-\omega_{i+1}/\omega_i}=\log\sum_{k>i}D_k-\log D_i.
```

**Step 4.** `bt_sampler_scale()` receives the scalar law for proposal scales.
For Dirichlet cells use the largest marginal SD, since with
$`A=\sum_i\alpha_i`$ and `fraction` $`f_i=\alpha_i/A`$,
$`D_i\sim\operatorname{Beta}(\alpha_i,A-\alpha_i)`$ has variance
$`f_i(1-f_i)/(A+1)`$.

## What must not change

Use the branch indicator even when all weights equal one. Inactive regression slopes contribute zero.

## Decisions

None recorded

## Checks

* `tests/testthat/test-nested-weights.R`
* `tests/testthat/test-sparse-selection.R`
* `tests/testthat/test-bias-model-jumps.R`
