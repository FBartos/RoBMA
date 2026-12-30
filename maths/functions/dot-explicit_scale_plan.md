<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Independently specified random-effect scales

Builds the scale part of a multivariate random specification and
its kernel weights for [`.component_scales()`](dot-component_scales.md).

| | |
| --- | --- |
| Function | `.explicit_scale_plan()` in [R/component-scale.R](../../R/component-scale.R) |
| Refers to | [`.component_scales()`](dot-component_scales.md) |
| Referred to by | [`.component_scales()`](dot-component_scales.md) |
| Name also occurs in | `.resolve()` |

## Model and estimand of explicit SD priors

A homogeneous block has a single SD. For a heterogeneous block with
$`p`$ independent SD units draw $`s_j\sim F_j`$ independently, except
where a declared allocation supplies the scales instead. Conditional
on scales and coefficient correlation $`R`$, group coefficients are
normal with covariance $`G_{ij}=s_{h(i)}s_{h(j)}R_{ij}`$ for unit map $`h`$.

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
* `tests/testthat/test-exchangeable.R`
