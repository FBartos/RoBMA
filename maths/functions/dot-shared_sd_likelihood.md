<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint likelihood with a shared moderator and SD

[`.ordinate_plan()`](dot-ordinate_plan.md) uses this score when a moderator supplies the common SD.

| | |
| --- | --- |
| Function | `.shared_sd_likelihood()` in [R/density-control.R](../../R/density-control.R) |
| Refers to | [`.ordinate_plan()`](dot-ordinate_plan.md) |
| Referred to by | [`.ordinate_plan()`](dot-ordinate_plan.md), [`.scalar_plan()`](dot-scalar_plan.md) |
| Name also occurs in | `.ordinate_plan()`, `.scalar_plan()` |

## Model and estimand of the shared coefficient likelihood

For a Gaussian random-effects model let $`s`$ denote both the moderator
coefficient and the SD. With other contributions $`m`$, moderator column
$`x`$, sampling covariance $`V`$ and unit-scale random covariance
$`K`$, the joint data law is $`N(m+xs,V+s^2K)`$. The target is its
log likelihood at each proposed draw.

## Derivation

**Step 1.** `.shared_sd_axes()` orders the changed coordinate before its alias.
Copying `axes[1]` to `axes[2]` updates both occurrences of $`s`$.
Rebuild every proposed ordered increment as total times share.

**Step 2.** With $`r=y-m-xs`$ and $`C=V+s^2K`$, `.joint_log_lik()` scores
the complete proposal. For the unweighted Gaussian law this gives

```math
-\tfrac12[n\log(2\pi)+\log|C|+r^\top C^{-1}r].
```

## What must not change

The prior on the shared primitive enters the outer kernel once.
Neither alias is invariant under replacement.

## Decisions

None recorded

## Checks

`tests/testthat/test-shared-sd-density.R`.
