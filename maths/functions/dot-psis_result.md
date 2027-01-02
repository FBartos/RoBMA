<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Predictive criteria from posterior log scores

`.score()` passes the columns defined by [`.score_target()`](dot-score_target.md) to PSIS-LOO
or WAIC. `loo_weights.brma()` returns normalized deletion weights.

| | |
| --- | --- |
| Function | `.psis_result()` in [R/comparison.R](../../R/comparison.R) |
| Refers to | [`.score_target()`](dot-score_target.md) |
| Referred to by | [`.deletion_moments()`](dot-deletion_moments.md), [`.score_target()`](dot-score_target.md), [`loo_model_weights.brma()`](loo_model_weights.brma.md) |
| Name also occurs in | `.score()` |

## Model and estimand of pointwise predictive accuracy

Let $`l_{si}`$ be the log score for deletion $`i`$ at full posterior
draw $`s`$. Write $`L_i=\log[S^{-1}\sum_s\exp(l_{si})]`$.
LOO targets the log mean of the deleted factor under the posterior
excluding $`i`$. For powered fits this factor includes the full power.
WAIC uses the same log scores in
$`\sum_i[L_i-\widehat{\mathrm{Var}}_s(l_{si})]`$ using the sample variance.

## Derivation

1. Dividing the full posterior by the deleted factor gives raw ratios
   proportional to $`\exp(-l_{si})`$. `loo::loo()` smooths these ratios
   for varying columns. With normalized weights $`w_{si}`$ the estimate
   is $`e_i=\log\sum_s w_{si}\exp(l_{si})`$ and $`p_i=L_i-e_i`$.
2. Subtract each column maximum `shift` first. This leaves relative
   ratios and $`p_i`$ unchanged. Unless supplied, `loo::relative_eff()`
   gets the exponentiated centered scores and chain IDs. Restore the
   shift to `elpd_loo` and form `looic` as $`-2e_i`$.
3. Constant columns have $`w_{si}=1/S`$, $`p_i=0`$ and effective size $`S`$.
   Store zero log weights with log normalizer $`\log S`$. `check_loo.brma()`
   flags unavailable Pareto shape estimates and values above
   $`\min(1-1/\log_{10} S,0.7)`$.
4. Sum each pointwise metric over $`k`$ units. The reported SE is
   $`\sqrt{k}`$ times its across-unit sample SD. For WAIC `.score()`
   sends the original log scores to `loo::waic()`.

## What must not change

Restore all location constants to the predictive scores. The normalized
weights sum to one over draws separately for every deletion.

## Decisions

None recorded

## Checks

* `tests/testthat/test-comparison.R`
* `tests/testthat/test-influence.R`
