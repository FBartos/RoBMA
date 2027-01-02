<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Predictive law for one deleted estimate

Provides [`log_lik.brma()`](log_lik.brma.md) and deletion diagnostics with a row law at each draw.

| | |
| --- | --- |
| Function | `.selection_deletion()` in [R/selection-delete.R](../../R/selection-delete.R) |
| Refers to | [`.effect_scores()`](dot-effect_scores.md), [`.sampling_scores()`](dot-sampling_scores.md), [`.selection_parts()`](dot-selection_parts.md), [`log_lik.brma()`](log_lik.brma.md), [`rm_mv_terms()`](rm_mv_terms.md) |
| Referred to by | [`.loo_predictive_normal()`](dot-loo_predictive_normal.md), [`.sampling_deletion()`](dot-sampling_deletion.md), [`.sampling_scores()`](dot-sampling_scores.md), [`log_lik.brma()`](log_lik.brma.md) |
| Name also occurs in | `.gaussian_cdf()`, `.gaussian_density()`, `.loo_predictive_normal()`, `log_lik.brma()` |

## Model and estimand of selected estimate scores

Publication is conditioned on no random effects here. [`.effect_scores()`](dot-effect_scores.md) and [`.sampling_scores()`](dot-sampling_scores.md) average over such effects. With sampling integrated, a block
has Gaussian base $`N(m,M)`$ tilted by $`W(y)/E W(Y)`$. The reporting
weight is a product over eligible rows or a product over publications of
the weight at the smallest eligible p-value. For each row the target is
$`p(y_i|y_{-i})`$ under this law, plus its predictive moments and tails.
With sampling conditioned, [`.sampling_scores()`](dot-sampling_scores.md) has the target. It retains the errors of other estimates.

## Derivation

**Step 1.** Expand the Gaussian quadratic in $`y_i`$ with precision $`Q=M^{-1}`$.
Completing the square gives `variance` and `mean` in `.selection_conditional()`
or its batched form [`rm_mv_terms()`](rm_mv_terms.md):

```math
v_i=1/Q_{ii},\qquad m_i^*=y_i-v_i[Q(y-m)]_i.
```

**Step 2.** The block normalizer cancels against the marginal density of the remaining
observations. `.conditional_weights()` drops constant product factors.
For best selection replace each candidate rank by its minimum with the
best observed eligible sibling rank, then look up that rank's weight.
An exempt candidate has weight one. Thus with $`w_i`$ the resulting step,

```math
p(x|y_{-i})=\frac{\phi_{v_i}(x-m_i^*)w_i(x)}{E_{X\sim N(m_i^*,v_i)}w_i(X)}.
```

**Step 3.** Return these Gaussian parameters and weights for [`.selection_parts()`](dot-selection_parts.md)
and `.selected_moments()`. For conditioned sampling return the integrated
result directly. Batches concatenate draws in their input order.

## What must not change

Use the original SE for thresholds. Rank by p-value even for nonmonotone
weights. Permitted case powers multiply the complete log score in
[`log_lik.brma()`](log_lik.brma.md). They leave predictive moments and tails unpowered.

## Decisions

None recorded

## Checks

`tests/testthat/test-selection-predictions.R` and `tests/testthat/test-maths-reconstruction.R`.
