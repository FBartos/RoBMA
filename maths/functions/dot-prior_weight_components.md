<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Marginal prior of a publication weight

Supplies coefficient panels and [`.prior_weights()`](dot-prior_weights.md).

| | |
| --- | --- |
| Function | `.prior_weight_components()` in [R/prior-weights.R](../../R/prior-weights.R) |
| Refers to | [`.prior_weights()`](dot-prior_weights.md), [`wf_cumulative()`](wf_cumulative.md), [`wf_independent()`](wf_independent.md) |
| Referred to by | [`.plot_prior_overlay()`](dot-plot_prior_overlay.md), [`.prior_weights()`](dot-prior_weights.md) |
| Name also occurs in | `.omega_prior()`, `.prior_weights()` |

## Model and estimand of the bin-specific prior mixture

For branch $`B`$ with probabilities $`\pi_b`$, let $`W_i`$
denote the relative weight in displayed interval $`i`$. Use all
branches or condition on selection branches $`S`$. In either case,
with `keep` $`=S`$ denoting the retained set, compute

```math
P(W_i\in A\mid B\in S)=\sum_{b\in S}\frac{\pi_b}{\sum_{k\in S}\pi_k}P(W_i\in A\mid B=b).
```

## Derivation

**Step 1.** Use local intervals for a single branch when requested.
Otherwise `bias$map` gives the corresponding local `bin` $`j`$.
Non-selection and reference bins have a point mass at one.
Fixed bins have their declared atom. Independent bins use the
supplied law or its exponential image from [`wf_independent()`](wf_independent.md).

**Step 2.** For [`wf_cumulative()`](wf_cumulative.md) write the spacings as independent unit-rate
gamma variables of shapes $`\alpha_k`$ divided by their sum.
The tail and preceding sums before division are independent gammas,
so their normalized tail has law

```math
\omega_j\sim\operatorname{Beta}\left(\sum_{k=j}^K\alpha_k,\sum_{k<j}\alpha_k\right),\quad j>1.
```

**Step 3.** Pass the point location or these two beta shapes to BayesTools
`prior()` and attach `mass` to each law.

## What must not change

These are marginal laws. Different intervals can share the same random weight.

## Decisions

None recorded

## Checks

* `tests/testthat/test-prior-display.R`
* `tests/testthat/test-maths-selection.R`
