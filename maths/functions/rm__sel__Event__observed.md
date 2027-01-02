<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Observed publication weight

Supplies the numerator to [`Event::evaluate()`](rm__sel__Event__evaluate.md) and `Event::logpdf()`.

| | |
| --- | --- |
| Function | `rm::sel::Event::observed()` in [src/selection_event.h](../../src/selection_event.h) |
| Refers to | [`.bias_plan()`](dot-bias_plan.md), [`rm::sel::Event::evaluate()`](rm__sel__Event__evaluate.md) |
| Referred to by | [`Selected::logDensity()`](Selected__logDensity.md), [`prior_weightfunction()`](prior_weightfunction.md), [`rm::sel::Event::conditional_ac()`](rm__sel__Event__conditional_ac.md), [`rm::sel::Event::evaluate()`](rm__sel__Event__evaluate.md), [`rm::sel::Event::normalizer_cov()`](rm__sel__Event__normalizer_cov.md) |
| Name also occurs in | `.average_layout()`, `.bias_panel()`, `.blup_draws()`, `.chart_regplot()`, `.conditional_effect_moments()`, `.new_count_sizes()`, `.outcome_id()`, `.reference_design()`, `.selection_frame()`, `.z_conditional_selected()`, `.z_design()`, `print.summary.zplot_brma()`, `summary.zplot_brma()`, `src/mv_postfit.cpp`, `src/rm_selection_batch.h`, `src/selection_event.h`, `src/selection_exchange.h`, `src/selection_integrals.cpp`, `src/selection_jags.cpp`, `src/selection_repeat.h` |

## Model and estimand of the publication event

For a Gaussian candidate vector, let $`b_i`$ index the interval of the signed
outcome at sampling-SE cutoffs from [`.bias_plan()`](dot-bias_plan.md). Bin $`b`$ has relative
weight $`w_b`$ and rank $`r_b`$ in increasing local p-value order.
With eligible rows $`E`$ and publications $`G`$, the alternatives are

```math
H_{\rm product}(y)=\prod_{i\in E} w_{b_i},\qquad H_{\rm best}(y)=\prod_{g\in G} W_{\min_{i\in g\cap E}r_{b_i}},\qquad W_{r_b}=w_b.
```

An empty event contributes one. The target is $`\log H(y)`$.

## Derivation

1. Skip zero `region` entries. Convert each other entry to a zero-based bin.
2. Sum log weights for product. For best, start `winner` above all ranks,
   take successive minima and look up `W` once. `publications` masks
   other groups in turn and adds their separate log contributions.

## What must not change

The smallest p-value wins even when another bin has greater weight. Keep exempt rows in the Gaussian density.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-grouped.R`
* `tests/testthat/test-maths-selection.R`
