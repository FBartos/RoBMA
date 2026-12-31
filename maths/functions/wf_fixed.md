<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Fixed relative publication weights

Declares constants for [`prior_weightfunction()`](prior_weightfunction.md).

| | |
| --- | --- |
| Function | `wf_fixed()` in [R/bias.R](../../R/bias.R) |
| Refers to | [`.bias_code()`](dot-bias_code.md), [`prior_weightfunction()`](prior_weightfunction.md) |
| Referred to by | [`prior_weightfunction()`](prior_weightfunction.md) |
| Name also occurs in | none |

## Model and estimand of fixed weights

The prior on the local weight vector is the point mass
$`\delta_{\omega}`$, with $`\omega_1=1`$ and $`\omega_j\ge0`$.

## Derivation

Each bin has a single possible weight, so [`.bias_code()`](dot-bias_code.md) reads it
directly from `omega`.

## Decisions

None recorded

## Checks

* `tests/testthat/test-prior-display.R`
* `tests/testthat/test-maths-selection.R`
