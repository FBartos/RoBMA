<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian publication normalizer

Shared target of replay and the likelihood in `Event::logpdf()`.

| | |
| --- | --- |
| Function | `rm::sel::Event::normalizer_cov()` in [src/selection_integrals.cpp](../../src/selection_integrals.cpp) |
| Refers to | [`rm::sel::Event::dense()`](rm__sel__Event__dense.md), [`rm::sel::Event::factor_integral_ptr()`](rm__sel__Event__factor_integral_ptr.md), [`rm::sel::Event::full_factor()`](rm__sel__Event__full_factor.md), [`rm::sel::Event::nested()`](rm__sel__Event__nested.md), [`rm::sel::Event::observed()`](rm__sel__Event__observed.md) |
| Referred to by | none |
| Name also occurs in | `src/selection_event.h`, `src/selection_integrals.cpp`, `src/selection_r.cpp` |

## Model and estimand of the full publication normalizer

At fixed retained sources let $`X\sim N(m,C)`$ be a new candidate,
possibly singular. Given the relative weight of [`Event::observed()`](rm__sel__Event__observed.md),
compute $`\log Z`$ where

```math
Z=\int H(x)\,dP_{m,C}(x)=\int H(m+Lz)\prod_i\varphi(z_i)\,dz,\quad LL^\top=C.
```

## Derivation

1. Empty events and unit weights give zero on log scale. Distinct best
   publications have independent integrated sources by construction,
   so `publications` adds their log expectations after masking other rows.
2. `cached_cov` tries [`Event::full_factor()`](rm__sel__Event__full_factor.md) and nested covariance plans.
   `normalizer_r1` calls [`Event::factor_integral_ptr()`](rm__sel__Event__factor_integral_ptr.md) and
   `normalizer_nested` uses the cached version of [`Event::nested()`](rm__sel__Event__nested.md).
3. `normalizer_dense` can first factor just the eligible submatrix,
   then tries nested integration in SE and original units before
   [`Event::dense()`](rm__sel__Event__dense.md). `normalizer` can use an existing Gaussian factor.
   A singular candidate permits a zero pivot in the transform.

## What must not change

Only independent event components factor. The standard normal expectation remains defined without a density for the candidate. A valid denominator must be positive.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-cache.R`
* `tests/testthat/test-selection-grouped.R`
* `tests/testthat/test-maths-selection.R`
