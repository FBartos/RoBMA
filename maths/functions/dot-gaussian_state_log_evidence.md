<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Evidence at specified gates and mixture choices

Resolve the laws conditional on a model state.

| | |
| --- | --- |
| Function | `.gaussian_state_log_evidence()` in [R/evidence.R](../../R/evidence.R) |
| Refers to | [`.gaussian_evidence()`](dot-gaussian_evidence.md), [`.integrate_heterogeneity()`](dot-integrate_heterogeneity.md) |
| Referred to by | [`.bridge_estimate()`](dot-bridge_estimate.md), [`.log_evidence()`](dot-log_evidence.md) |
| Name also occurs in | `.bridge_estimate()`, `.log_evidence()` |

## Model and estimand of the Gaussian state evidence

For gate assignments $`g`$ and any specified mixture labels, let
$`p_c`$ be the conditional probabilities of the remaining components.
The target is $`\log\sum_c p_c\,p(y\mid g,c)`$.

## Derivation

1. Substitute `nulls` for every ID in an inactive group and select any
   specified `mix_choice`. The probabilities of fixed labels belong outside.
2. A constant multiplier $`d_j`$ gives $`x_j(d_j\beta_j)=(d_j x_j)\beta_j`$.
   Scale `design`, keeping the prior coordinate and its original measure.
3. `BayesTools::bt_components()` takes the resolved `laws`. For each
   returned branch add its log probability to [`.integrate_heterogeneity()`](dot-integrate_heterogeneity.md)
   applied to [`.gaussian_evidence()`](dot-gaussian_evidence.md). Sum exponentials relative to their maximum.

## What must not change

The direct calculation requires constant multipliers and eligible coefficient
priors. A stochastic multiplier remains part of the joint bridge.

## Decisions

None recorded

## Checks

`tests/testthat/test-evidence.R` and `tests/testthat/test-milestone6-product-bridge.R`
