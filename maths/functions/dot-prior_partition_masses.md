<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior probabilities of intervals and boundary points

Partitions the target in its own units for directional and logical tests.

| | |
| --- | --- |
| Function | `.prior_partition_masses()` in [R/hypothesis.R](../../R/hypothesis.R) |
| Refers to | [`.scalar_prior_cases()`](dot-scalar_prior_cases.md), [`.scalar_probability()`](dot-scalar_probability.md) |
| Referred to by | [`.hypothesis_source()`](dot-hypothesis_source.md) |
| Name also occurs in | `.hypothesis_source()` |

## Model and estimand of a prior partition

For increasing thresholds $`t_1,\ldots,t_m`$, return the prior
probabilities under the test event $`E`$ of the ordered cells

```math
(-\infty,t_1),\{t_1\},(t_1,t_2),\ldots,\{t_m\},(t_m,\infty).
```

A scalar case $`k`$ has raw quantity $`X_k`$, prior weight
$`p_k`$ and target $`T=w h(X_k)`$ with $`h(x)=x`$,
$`x^2`$ for a nonnegative SD, or $`\log x`$ for a positive SD.

## Derivation

**Step 1.** For a linear target `BayesTools::bt_linear_partition()` takes the
model, weights, thresholds, conditioning flag and gate, with optional
separate atoms and `eval_weights` for individual logical comparisons.

**Step 2.** For scalar targets [`.scalar_prior_cases()`](dot-scalar_prior_cases.md) supplies eligible cases,
expanding scale shifts. With `wt_vec` equal to
$`\pi_k=p_k/\sum_{j\in E}p_j`$, each cell $`C`$ has mass

```math
P(T\in C\mid E)=\sum_{k\in E}\pi_k P(w h(X_k)\in C\mid k).
```

**Step 3.** For a fixed case evaluate `.scalar_forward_value()` and use
`BayesTools::bt_on_bounds()` to resolve boundary roundoff.
For separate atoms retain the raw point and its probability so
each logical comparison evaluates that same point in its own units.

**Step 4.** Otherwise put $`y=t_i/w`$. Use [`.scalar_probability()`](dot-scalar_probability.md) at
$`y`$, $`\sqrt y`$ for nonnegative variance bounds, or
$`\exp y`$ for log SD. A negative variance bound lies below
support. Swap strict tails when $`w<0`$, retaining equality mass.
`BayesTools::bt_partition_cells()` takes the below, above and atom
vectors. Sum its cells with weights $`\pi_k`$.

## What must not change

Keep endpoints separate until strictness is known. A probability needs
no density Jacobian. With separate atoms the remaining cells alone
need not sum to one.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-marginal-means.R` and `tests/testthat/test-ordered-levels.R`
