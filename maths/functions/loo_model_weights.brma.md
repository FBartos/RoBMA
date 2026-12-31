<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Predictive weights across models

Combines comparable pointwise LOO results from [`.psis_result()`](dot-psis_result.md).

| | |
| --- | --- |
| Function | `loo_model_weights.brma()` in [R/comparison.R](../../R/comparison.R) |
| Refers to | [`.psis_result()`](dot-psis_result.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of stacking and pseudo-BMA

Given `elpd` entries $`e_{im}`$ for unit $`i`$ and model $`m`$, stacking
chooses nonnegative weights summing to one to maximize

```math
\sum_i\log\sum_m w_m\exp(e_{im}).
```

Pseudo-BMA normalizes $`\exp(\sum_i e_{im})`$ over models.

## Derivation

1. Align deletion units via `.comparable_scores()`. The number of
   posterior draws may vary by model.
2. When necessary subtract a common row maximum from `elpd`. This
   subtracts a constant from the objective of `loo::stacking_weights()`.
3. Pass original scores to `loo::pseudobma_weights()` for pseudo-BMA.
   With `BB` average normalized weights over `BB_n` bootstrap draws
   replacing the sum by $`k\sum_i b_i e_{im}`$ with
   $`b\sim\mathrm{Dirichlet}(\alpha,\ldots,\alpha)`$ on $`k`$ units.

## What must not change

These weights combine models. PSIS weights combine posterior draws.

## Decisions

None recorded

## Checks

* `tests/testthat/test-comparison.R`
* `tests/testthat/test-maths-likelihood-reference.R`
