<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Publication weight conditional on a common factor

Inner expectation for [`Event::factor_integral_ptr()`](rm__sel__Event__factor_integral_ptr.md).

| | |
| --- | --- |
| Function | `rm::sel::Event::conditional_ac()` in [src/selection_integrals.cpp](../../src/selection_integrals.cpp) |
| Refers to | [`rm::sel::Event::factor_integral_ptr()`](rm__sel__Event__factor_integral_ptr.md), [`rm::sel::Event::observed()`](rm__sel__Event__observed.md), [`rm::sel::eval_active_row()`](rm__sel__eval_active_row.md) |
| Referred to by | [`rm::sel::Event::factor_integral_ptr()`](rm__sel__Event__factor_integral_ptr.md), [`rm::sel::Event::nested()`](rm__sel__Event__nested.md), [`rm::sel::eval_active_row()`](rm__sel__eval_active_row.md) |
| Name also occurs in | `src/selection_event.h`, `src/selection_integrals.cpp`, `src/selection_types.h` |

## Model and estimand of the conditional publication weight

For one publication under best, or any product block, let signed candidates
be $`X_i=s\mu_i+l_i z+d_i\epsilon_i`$, with orientation $`s=\pm1`$,
fixed factor $`z`$ and independent standard normal residuals.
The target is $`\log E[H(X)\mid z]`$ using the bins of [`Event::observed()`](rm__sel__Event__observed.md)
on already oriented outcomes.

## Derivation

**Step 1.** At `center` $`=s\mu_i+l_i z`$, `probabilities` or the inline
calculation gives bin probabilities $`p_{ij}`$ by normal CDF
differences as in [`eval_active_row()`](rm__sel__eval_active_row.md). For zero `sd` put all mass in
`forced_bin` if supplied, else compare the center to each cutoff
times `se`. Equality belongs above a direct cut and below a reflected cut.

**Step 2.** Conditional independence gives `product` for eligible rows $`E`$

```math
\log E[H_{\rm product}\mid z]=\sum_{i\in E}\log\sum_j p_{ij}w_j.
```

**Step 3.** For best, `current` is the probability distribution of the smallest
rank so far. Start with unit mass above all ranks. For each eligible
row set `next` by conditioning on the previous rank and the new bin

```math
P_{\rm next}(k)=\sum_{h,j:\min(h,r_j)=k}P_{\rm current}(h)p_{ij}.
```

Sum the final probabilities times `W` before taking the log, giving
the sentinel weight one. A single random row also permits a log-scale
sum with weights $`W_{r_j}`$.

## What must not change

Retain the sign of each loading relative to the others. Conditioning on the factor permits multiplication only for the product rule.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-selection.R`
* `tests/testthat/test-selection-grouped.R`
