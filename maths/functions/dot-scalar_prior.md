<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior law on the reported test scale

Averages the transformed laws of the eligible states.

| | |
| --- | --- |
| Function | `.scalar_prior()` in [R/scalar-evaluate.R](../../R/scalar-evaluate.R) |
| Refers to | [`.law_variance_zero_density()`](dot-law_variance_zero_density.md), [`.multi_split_zero_density()`](dot-multi_split_zero_density.md), [`.point_evidence()`](dot-point_evidence.md), [`.scalar_prior_cases()`](dot-scalar_prior_cases.md), [`.scalar_probability()`](dot-scalar_probability.md), [`.scalar_projection()`](dot-scalar_projection.md), [`.split_zero_density()`](dot-split_zero_density.md) |
| Referred to by | [`.allocation_cases()`](dot-allocation_cases.md), [`.project_target()`](dot-project_target.md), [`.scalar_prior_cases()`](dot-scalar_prior_cases.md), [`.scalar_projection()`](dot-scalar_projection.md), [`.scalar_target()`](dot-scalar_target.md), [`.scale_shift_law_prob()`](dot-scale_shift_law_prob.md) |
| Name also occurs in | `.prior_at()` |

## Model and estimand of the reported prior

For state $`j`$ with probability $`\pi_j`$ and raw value $`X_j`$,
the tested variable is $`Y=w g(X_j)`$ for nonzero $`w`$ and
identity, square on nonnegative SDs or logarithm on positive SDs.
Conditional on eligible states $`E`$, `need = "all"` returns the
continuous density, strict tails and atom at `threshold` $`t`$.
With `"density"` or `"probability"`, use only the requested density
or tails and the atom. Other fields can be zero placeholders.

## Derivation

**Step 1.** [`.scalar_prior_cases()`](dot-scalar_prior_cases.md) expands model and slope mixtures.
For a deterministic raw point evaluate `.scalar_forward_value()`
and align it to the comparison boundary with `BayesTools::bt_on_bounds()`.

**Step 2.** Otherwise set $`z=t/w`$ and call [`.scalar_probability()`](dot-scalar_probability.md) at
$`x=g^{-1}(z)`$. For identity, log and square respectively
the inverse derivatives in absolute value are

```math
\left|\frac{dx}{dt}\right|=\frac{1}{|w|},\qquad \frac{\exp(z)}{|w|},\qquad \frac{1}{2|w|\sqrt z}\quad(z>0\ \text{for square}).
```

Multiply the density only. At variance zero use the right
limit from [`.law_variance_zero_density()`](dot-law_variance_zero_density.md), [`.split_zero_density()`](dot-split_zero_density.md)
or [`.multi_split_zero_density()`](dot-multi_split_zero_density.md) as applicable. For $`X=T e^S`$
with independent $`S\sim N(\mu,\sigma^2)`$, conditioning on
$`S`$ gives $`f_{X^2}(0+)=f_{T^2}(0+)e^{-2\mu+2\sigma^2}`$
by averaging the inverse scale $`e^{-2S}`$. The SD density
alone does not determine this limit, because it is zero for a
root of order two, whose variance density is finite.
Exchange strict tails for $`w<0`$.

**Step 3.** For each output $`A`$, multiply the corresponding row of `values`
by the normalized `probability` vector:

```math
A(t\mid E)=\frac{\sum_{j\in E}\pi_j A_j(t)}{\sum_{j\in E}\pi_j}.
```

## What must not change

Mix transformed atoms by probability. The same event and reporting
units must enter [`.scalar_projection()`](dot-scalar_projection.md) and [`.point_evidence()`](dot-point_evidence.md).

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-scalar-tests.R` and `tests/testthat/test-density.R`.
