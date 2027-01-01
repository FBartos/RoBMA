<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Independently specified random-effect scales

Builds the scale part of a multivariate random specification and
its kernel weights for [`.component_scales()`](dot-component_scales.md).

| | |
| --- | --- |
| Function | `.explicit_scale_plan()` in [R/component-scale.R](../../R/component-scale.R) |
| Refers to | [`.component_scales()`](dot-component_scales.md) |
| Referred to by | [`.component_scales()`](dot-component_scales.md), [`.resolve()`](dot-resolve.md) |
| Name also occurs in | `.resolve()` |

## Model and estimand of explicit SD priors

A homogeneous block has a single SD. For a heterogeneous block with
$`p`$ independent SD units draw $`s_j\sim F_j`$ independently, except
where an allocation supplies the scales. For unit map $`h`$ and
coefficient correlation $`R`$, set $`G_{ij}=s_{h(i)}s_{h(j)}R_{ij}`$.
Given these parameters, coefficients stacked by group are jointly
normal with covariance $`K\otimes G`$, where $`K`$ is the group
covariance after scaling (identity for independent groups).

## Derivation

**Step 1.** `.explicit_sd_laws()` resolves a local block or covariance SD
before inherited defaults. `.coefficient_laws()` applies term
overrides then individual labels. Repeated laws have separate draws.

**Step 2.** For independent axes `.independent_axis_plan()` factors out
$`t=\sqrt{\sum_j s_j^2/p}`$. It expands `axis` through `sd_index`,
giving multipliers $`m_i=s_{h(i)}/t`$ so that

```math
G_{ij}=t^2 m_i m_j R_{ij}.
```

**Step 3.** Store $`m_i m_j R_{ij}`$ in `expressions` for each kernel pair.
At the zero vector use one as the divisor, keeping all multipliers
and the resulting covariance zero.

## What must not change

Count SD units once. The RMS is derived and has no additional prior.
No automatic inclusion gates enter an explicit plan.

## Decisions

None recorded

## Checks

* `tests/testthat/test-explicit-sd.R`
* `tests/testthat/test-coefficient-coding.R`
