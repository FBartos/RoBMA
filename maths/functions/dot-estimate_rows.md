<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior rows for effect estimates

Selects the posterior population for fitted, pooled and random effects.

| | |
| --- | --- |
| Function | `.estimate_rows()` in [R/estimates.R](../../R/estimates.R) |
| Refers to | none |
| Referred to by | [`fitted.brma()`](fitted.brma.md), [`pooled_effect.brma()`](pooled_effect.brma.md), [`predict.brma()`](predict.brma.md) |
| Name also occurs in | `.chart_forest()`, `.estimate_result()`, `.random_condition()`, `fitted.brma()`, `predict.brma()` |

## Model and estimand of conditional estimates

Let $`(M,\theta)`$ have the model-averaged posterior given the fitted data.
For an event $`A`$ the target law of a reported draw $`h`$ has CDF

```math
F_A(x)=\frac{\Pr(h(M,\theta)\le x,A\mid y)}{\Pr(A\mid y)}.
```

Unconditional estimates use the whole posterior. Location uses intercept
inclusion, or any location term when there is no intercept event. Heterogeneity
uses the common inclusion event or the union over eligible sources.

## Derivation

1. Read the supplied mask or the requested columns of `events`. For a union
   use `rowSums` greater than zero. Exclude structurally absent roots.
2. The empirical numerator and denominator have the same draw count divisor.
   Keep the selected rows of `values` and of both mixture matrices in order.

## What must not change

Keep joint rows intact. A sampled zero does not establish exclusion.

## Decisions

None recorded

## Checks

* `tests/testthat/test-prediction-parity.R`
* `tests/testthat/test-draws.R`
