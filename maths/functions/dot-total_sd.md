<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Realized aggregate SD

| | |
| --- | --- |
| Function | `.total_sd()` in [R/variance.R](../../R/variance.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.sd_components()` |

## Model and estimand of the gated total

Given slab SD $`t`$ and realized block multipliers $`m_j`$,
the variance-additive SD is $`t\sqrt{\sum_j m_j}`$.

## Derivation

With switches sum the columns of `.mv_shares()` before taking the
square root, otherwise keep the original `tau`.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-declared-priors.R`.
