<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian branches of a clustered bias average

Selects an additional conditional update without changing the observation graph.

| | |
| --- | --- |
| Function | `.gaussian_average()` in [R/gaussian-average.R](../../R/gaussian-average.R) |
| Refers to | [`.average_bias_nodes()`](dot-average_bias_nodes.md), [`.average_layout()`](dot-average_layout.md), [`.average_location()`](dot-average_location.md), [`.average_scale_nodes()`](dot-average_scale_nodes.md), [`.default_bias_set()`](dot-default_bias_set.md) |
| Referred to by | none |
| Name also occurs in | `.declare_samplers()` |

## Model and estimand of the Gaussian labels

Given a label in $`\{1,8,9\}`$, use the normal sampling model
$`y=X\beta+bs+Zu+\epsilon`$, with a zero, PET or PEESE contribution
$`bs`$, Gaussian random effects and known sampling errors.

## Derivation

1. Require [`.default_bias_set()`](dot-default_bias_set.md) and the independent switched normals
   of [`.average_location()`](dot-average_location.md).
2. Bind [`.average_bias_nodes()`](dot-average_bias_nodes.md) and [`.average_scale_nodes()`](dot-average_scale_nodes.md).
3. Use [`.average_layout()`](dot-average_layout.md) only when the complete marginal covariance
   and predictor have one of the supported forms.

## What must not change

Labels outside this conditional set still have their graph updates. A missing declaration leaves all original transitions in place.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
