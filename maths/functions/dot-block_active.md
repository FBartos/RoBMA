<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Inclusion and positive variance

Defines populations for conditional scales, allocations, plots and posterior draws.

| | |
| --- | --- |
| Function | `.block_active()` in [R/predict.R](../../R/predict.R) |
| Refers to | none |
| Referred to by | [`.selector_display()`](dot-selector_display.md), [`pooled_heterogeneity.brma()`](pooled_heterogeneity.brma.md) |
| Name also occurs in | `.allocation_state()`, `.block_display()`, `.heterogeneity_event()`, `.random_condition()`, `.random_display()`, `.random_draw_events()`, `.scale_predictions()`, `.scale_rows()`, `.share_active()`, `.summary_blocks()`, `pooled_heterogeneity.brma()` |

## Model and estimand of active random sources

Let $`A_j`$ denote inclusion of block $`j`$ and
$`A(B)=\bigcup_{j\in B}A_j`$. For a gated share of $`B`$ in split
$`S`$, require $`A(B)\cap A(S\setminus B)`$ and any applicable
positive-root condition. One active competitor suffices. Use the
enclosing split for a nested share and omit undefined ratios.

## Derivation

1. Use the intersection of gates along each `path`, or the event
   for the owning SD or switch. Form the union into `active`.
2. Distinguish inclusion from positive support. A mixture assigns mass
   $`\sum_k p_k 1\{U_k>0\}`$ to positive scales for its nonnegative
   components with upper bounds $`U_k`$. Read the selected prior or null
   branch and its component choices for the realized positive-root mask.
3. Cluster allocation combines its inclusion with positive common SD.
   `.share_active()` checks positive common SD where applicable and
   intersects the two unions for gated or component scales.

## What must not change

An included point zero and an excluded nonzero null are different events.
Never classify inclusion by thresholding a posterior coefficient.

## Decisions

None recorded

## Checks

* `tests/testthat/test-draws.R`
* `tests/testthat/test-component-scale.R`
* `tests/testthat/test-prediction-parity.R`
