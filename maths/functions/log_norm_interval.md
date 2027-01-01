<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# A normal log interval probability

Supplies Gaussian bin masses to the quantile and z integrators.

| | |
| --- | --- |
| Function | `log_norm_interval()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`log_norm_tail_neg()`](log_norm_tail_neg.md) |
| Referred to by | [`rm_selected_chart_quantiles()`](rm_selected_chart_quantiles.md), [`rm_selection_step()`](rm_selection_step.md), [`rng_sel_intervals()`](rng_sel_intervals.md), [`zcl_sel_norm()`](zcl_sel_norm.md) |
| Name also occurs in | `src/mv_postfit.cpp` |

## Model and estimand of a normal log interval probability

For standard normal $`Z`$ return $`\log P(l<Z\le h)`$.
Empty intervals have log mass $`-\infty`$.

## Derivation

**Step 1.** In a left tail use $`a=\log\Phi(h)`$, $`b=\log\Phi(l)`$ from
[`log_norm_tail_neg()`](log_norm_tail_neg.md). Reflect positive intervals about zero first.
`log_phi_interval_cpp()` uses the same subtraction with R log tails.

```math
\log(e^a-e^b)=a+\log[-\operatorname{expm1}(b-a)].
```

**Step 2.** Across zero subtract the two exterior tails from one. The probability
helpers `norm_interval_prob_exact()` and `norm_interval_prob_fast()` work
before logging. The fast version drops intervals beyond ten SDs and
treats the full central ten SDs on either side as mass one.

**Step 3.** For log masses $`v_i`$, `vec_lse()` computes
$`m+\log\sum_i\exp(v_i-m)`$ with $`m=\max_i v_i`$.

## What must not change

Retain repeated terms when comparing mixture tails. Unconditional tiny
mass can be material after selection.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-regressions.R`
* `tests/testthat/test-maths-native-selection.R`
