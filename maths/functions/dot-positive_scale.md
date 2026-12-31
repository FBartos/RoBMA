<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Right limit of a scale density

| | |
| --- | --- |
| Function | `.positive_scale()` in [R/jeffreys.R](../../R/jeffreys.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.ordinate_plan()`, `.scalar_plan()` |

## Model and estimand of the ordinate at zero

For $`u=t^q`$, $`q=1,2`$, evaluate the right limit of the
posterior density on the requested scale. The Jacobian is
$`dt/du=1/(q t^{q-1})`$. With nonsingular `V`, $`h=O(t^2)`$
so the prior contribution $`h/(q t^q)`$ can be finite and
nonzero on the variance scale.

## Derivation

Replace zero by $`(10^{-4}\min\{\min_{s:t_s>0}t_s,\min_i\sqrt{V_{ii}}\})^q`$
using the smallest positive draw and sampling SD as reference
scales, leaving the Jacobian to the caller.

## What must not change

This is a numerical approximation to a limit. It adds no atom at zero.

## Decisions

None recorded

## Checks

`tests/testthat/test-jeffreys.R`.
