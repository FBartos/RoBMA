<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Two fractions of a fixed variance

Handles the fixed-root fallback of [`.scalar_probability()`](dot-scalar_probability.md) when the beta product method does not apply.

| | |
| --- | --- |
| Function | `.secondary_probability()` in [R/scalar-blocks.R](../../R/scalar-blocks.R) |
| Refers to | [`.multi_split_zero_density()`](dot-multi_split_zero_density.md), [`.scalar_probability()`](dot-scalar_probability.md) |
| Referred to by | [`.scalar_probability()`](dot-scalar_probability.md) |
| Name also occurs in | `.scalar_probability()` |

## Model and estimand of a nested SD

For independent continuous fractions $`U,V`$ of block and coefficient
variance and fixed scale $`M>0`$, the SD is $`X=M\sqrt{UV}`$.
We need the strict tails and density at $`x`$.

## Derivation

**Step 1.** For $`0<x<M`$ put `low` $`l=(x/M)^2`$. If $`V<l`$
the whole conditional law lies below $`x`$. Otherwise compare
$`U`$ with $`l/V`$ using `.split_law()`.

```math
F_X(x)=F_V(l)+\int_l^1 F_U(l/v) f_V(v)\,dv.
```

**Step 2.** Integrate the upper tail over the same interval. Differentiating cancels
the two lower-limit terms and gives

```math
f_X(x)=\int_l^1 f_U(l/v)\frac{2x}{M^2v} f_V(v)\,dv.
```

`BayesTools::bt_cdf()` and `BayesTools::bt_log_density()` evaluate the
secondary law directly. This fallback applies reversal only to the
primary split, so the secondary law must already describe $`V`$.
At zero use [`.multi_split_zero_density()`](dot-multi_split_zero_density.md).

## What must not change

Include the full lower interval in the CDF and the reciprocal fraction in the Jacobian.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-prior-variance.R`
* `tests/testthat/test-maths-prior-variance-identities.R`
* `maths/checks/prior-variance-identities.wl`
