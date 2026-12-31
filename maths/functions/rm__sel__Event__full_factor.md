<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Recovery of a diagonal plus rank-one covariance

Supplies [`Event::r1_logpdf()`](rm__sel__Event__r1_logpdf.md) and [`Event::factor_integral_ptr()`](rm__sel__Event__factor_integral_ptr.md).

| | |
| --- | --- |
| Function | `rm::sel::Event::full_factor()` in [src/selection_integrals.cpp](../../src/selection_integrals.cpp) |
| Refers to | [`rm::sel::Event::factor_integral_ptr()`](rm__sel__Event__factor_integral_ptr.md), [`rm::sel::Event::r1_logpdf()`](rm__sel__Event__r1_logpdf.md) |
| Referred to by | [`rm::sel::Event::normalizer_cov()`](rm__sel__Event__normalizer_cov.md) |
| Name also occurs in | `src/selection_event.h`, `src/selection_integrals.cpp` |

## Model and estimand of the one-factor representation

Given candidate covariance $`C`$, seek a representation
$`X_i=m_i+l_i Z+d_i\epsilon_i`$ with independent standard normals.
It must reproduce $`C_{ij}=l_i l_j+\mathbf1_{i=j}d_i^2`$.

## Derivation

**Step 1.** A diagonal matrix needs zero `load`. Otherwise take a correlated
pair $`a,b`$. If a third row $`c`$ correlates with both, division gives

```math
l_a^2=C_{ab}C_{ac}/C_{bc}.
```

For an isolated pair share the absolute correlation equally in
standardized units, $`l_a=\sqrt{C_{aa}|r_{ab}|}`$.

**Step 2.** Fix the factor sign by choosing the positive root. Set
$`l_i=C_{ia}/l_a`$ for other rows. Check all cross products and recover
`sd` as $`\sqrt{C_{ii}-l_i^2}`$.

**Step 3.** `full_factor` needs positive residuals for the joint density.
`factor` checks the eligible submatrix for an expectation only and
permits deterministic residuals to rounding precision.

## What must not change

A representation of the eligible rows alone cannot replace the joint density. Failure to factor leaves other integration routes available.

## Decisions

None recorded

## Checks

* `tests/testthat/test-mv-fastpaths.R`
* `tests/testthat/test-maths-selection.R`
