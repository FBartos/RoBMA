<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Moderator gates under selection

Declares the sampled intercepts that can absorb a change of fitted location.

| | |
| --- | --- |
| Function | `.selection_gates()` in [R/selection-gates.R](../../R/selection-gates.R) |
| Refers to | [`.average_location()`](dot-average_location.md) |
| Referred to by | none |
| Name also occurs in | `.declare_samplers()` |

## Model and estimand of the selection proposal

At one fixed selection label with independent conditional rows the
mean is $`o+Xb+Zz`$. Here $`X`$ is the fitted moderator design,
$`b`$ contains at most five independently gated normal coefficients,
and $`z`$ contains the independent sampled intercept innovations.

## Derivation

1. Obtain the location columns from [`.average_location()`](dot-average_location.md). Require a
   distinct switch per column. Both bias slopes are absent at these labels.
2. Match each sampled membership to the retained rows, one loading per
   term and one innovation per group. Leave other terms in the fixed offset.
3. Bind `selectedMean`, `prec`, cutoffs, direction and label-specific
   weights for the same observations. The graph scores the exact
   likelihood after compensating the change in $`Xb`$ through $`Zz`$.

## What must not change

Do not move correlated terms held in the offset. The predictor, weights and precision must refer to the same retained observations.

## Decisions

None recorded

## Checks

`tests/testthat/test-joint-gates.R` and `maths/checks/joint-gates.py`.
