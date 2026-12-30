<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Original intercept SD under allocation

Projects a two-axis Gaussian random block for `.block_prior()` or [`.random_prior()`](dot-random_prior.md).

| | |
| --- | --- |
| Function | `.shifted_axis()` in [R/prior-allocation.R](../../R/prior-allocation.R) |
| Refers to | [`.direction_density()`](dot-direction_density.md), [`.random_prior()`](dot-random_prior.md) |
| Referred to by | [`.direction_density()`](dot-direction_density.md), [`.random_prior()`](dot-random_prior.md) |
| Name also occurs in | `.block_prior()`, `.random_prior()` |

## Model and estimand of a shifted random SD

For a basis row $`w`$ and fitted covariance $`\Sigma`$ the original
coefficient SD is $`\sqrt{w^\top\Sigma w}`$. Suppose the two fitted
variances sum to $`m T^2 P`$, where $`m`$ is the local multiplier,
$`T`$ the root SD and $`P`$ the product of ancestor variance factors.

## Derivation

**Step 1.** Divide `row` by `scale` $`=\|w\|`$ to get $`(a,b)`$. Use zero
correlation for a diagonal block, the direct correlation law or
$`2X_{21}-1`$ for an unrestricted pair. [`.direction_density()`](dot-direction_density.md)
gives the law of $`Q`$ on this normalized row.

**Step 2.** Write $`P=MU`$ with fixed ancestor product $`M`$ and random
fraction `fraction` $`U`$. The quadratic form gives

```math
Y=\underbrace{\|w\|\sqrt{mM}}_{\mathrm{factor}} T\sqrt{UQ}.
```

With equal absolute entries and zero correlation, $`Q=1/2`$.

**Step 3.** For a fixed positive root map the direction or the product of direction
and outer share through a square root. For a continuous root integrate
over nodes of $`\sqrt{UQ}`$. Preserve zero roots unchanged.

## What must not change

Carry the sign of each entry into the covariance term. Only the row norm is unsigned.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-m5.R`
* `tests/testthat/test-explicit-sd.R`
