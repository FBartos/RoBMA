<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Level and multiple correlations of random coefficients

Supplies random-effect summaries and `.unit_target()` for unstructured blocks.

| | |
| --- | --- |
| Function | `.unit_correlation()` in [R/exchangeable.R](../../R/exchangeable.R) |
| Refers to | none |
| Referred to by | [`.unit_law()`](dot-unit_law.md) |
| Name also occurs in | `.random_measures()` |

## Model and estimand of exchangeable contrasts

Let $`u\sim N(0,G)`$ be the coefficient vector of a group.
Each mean-difference or orthonormal factor unit has covariance
$`\sigma^2 I`$ in contrast coordinates, with a separate unit for
each nonexchangeable partner in an interaction. Report the signed
correlation of two level deviations, or the multiple correlation
of a scalar with a whole unit.

## Derivation

**Step 1.** `.factor_units()` multiplies the relevant contrast entries across
axes to obtain each cell's row of weights. `.exchangeable_pairs()`
assigns weight one to an ordinary coefficient.

**Step 2.** Select rows `X` and `Y` of `basis`. For rows $`x=a^\top X`$ and
$`y=b^\top Y`$, `.covariance_product()` contracts `weights` over
the declared covariance pairs to give

```math
\mathrm{Cor}(xu,yu)=\frac{xGy^\top}{\sqrt{xGx^\top}\sqrt{yGy^\top}}.
```

**Step 3.** For `total`, the standardized right coordinates have identity
covariance. Regress the standardized scalar on them. Its slope
vector is their correlation vector $`r`$, hence explained variance
is $`r^\top r`$. Return $`\sqrt{\sum_k r_k^2}`$.

## What must not change

A zero variance leaves the correlation undefined. A rotation within a unit
preserves the multiple correlation and the reconstructed level effects.

## Decisions

`2026-10-30-centered-factors-are-exchangeable-units`

## Checks

* `tests/testthat/test-exchangeable.R`
