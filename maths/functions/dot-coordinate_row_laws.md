<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Active prior law of a coordinate

`.ordinate_plan()` and [`.ordered_joint_wu_zero_eval()`](dot-ordered_joint_wu_zero_eval.md) use these labels
to hold gate and mixture states fixed during replacement.

| | |
| --- | --- |
| Function | `.coordinate_row_laws()` in [R/density-ordered-support.R](../../R/density-ordered-support.R) |
| Refers to | [`.ordered_joint_wu_zero_eval()`](dot-ordered_joint_wu_zero_eval.md) |
| Referred to by | none |
| Name also occurs in | `.ordered_joint_wu_zero_eval()`, `.ordered_special_point_groups()`, `.ordinate_plan()` |

## Model and estimand of a row law

For gate $`G`$ and component choice $`K`$, the conditional prior is
$`X\mid G=g,K=k\sim F_{gk}`$. Index `law_on` or `law_off` by
`events` and then its component by `choices`. `moving` marks a resolved
law other than a point law.

## What must not change

A point component stays fixed even inside a mixture with continuous mass.
An absent law has key zero.

## Decisions

None recorded

## Checks

`tests/testthat/test-ordered-levels.R`.
