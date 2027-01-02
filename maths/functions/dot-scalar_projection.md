<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior draws of a reported scalar

Preserves the source rows and identifies structural atoms.

| | |
| --- | --- |
| Function | `.scalar_projection()` in [R/scalar-evaluate.R](../../R/scalar-evaluate.R) |
| Refers to | [`.cpc_target()`](dot-cpc_target.md), [`.scalar_prior()`](dot-scalar_prior.md), [`.scalar_target()`](dot-scalar_target.md), [`.split_values()`](dot-split_values.md) |
| Referred to by | [`.project_target()`](dot-project_target.md), [`.scalar_prior()`](dot-scalar_prior.md), [`.scalar_target()`](dot-scalar_target.md) |
| Name also occurs in | `.allocation_state()`, `.density_values()`, `.diagnostic_values()`, `.project_target()` |

## Model and estimand of a scalar posterior projection

Given the state event of [`.scalar_target()`](dot-scalar_target.md), the empirical posterior
of $`Y=w g(X)`$ assigns equal mass to each retained draw. Here
$`g`$ is identity, square or logarithm and $`X`$ is the raw
branch quantity before reporting.

## Derivation

**Step 1.** `.scalar_case_set()` selects eligible branches. Take their disjoint
union in `keep` and retain the original branch `index`. A direct
coordinate is $`b+kR`$, a fixed value $`b`$, or the allocation
from [`.split_values()`](dot-split_values.md). Multiply once by $`\sqrt{U_j}`$ per
path fraction. Exchangeable units supply their projected values.

**Step 2.** For rotated correlations put $`t=c\sqrt{(1-u)/u}`$ with
share $`u`$. Standardizing the shifted intercept covariance
gives $`(r+t)/\sqrt{1-r^2+(r+t)^2}`$ for fitted correlation
$`r`$. A partial coordinate $`u`$ instead maps to
$`l+u(h-l)`$ on its conditional interval, as in [`.cpc_target()`](dot-cpc_target.md).

**Step 3.** Apply each realized exponential slope multiplier before reporting.
A fixed intercept requires a fixed shift to stay an atom here.
Save `raw` and `values` separately. Thus for any test region
$`A`$ the empirical probability is

```math
\frac{\sum_{i:\,\mathrm{keep}_i}1\{w g(X_i)\in A\}}{\sum_i 1\{\mathrm{keep}_i\}}.
```

## What must not change

Use the same inclusion event as [`.scalar_prior()`](dot-scalar_prior.md). Structural
membership comes from the state, independent of repeated draw values.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-scalar-tests.R` and `tests/testthat/test-hypothesis-allocations.R`.
