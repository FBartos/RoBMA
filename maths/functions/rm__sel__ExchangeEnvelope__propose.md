<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Draw from the envelope and test all cuts

Implements one attempt under [`ExchangeEnvelope::build()`](rm__sel__ExchangeEnvelope__build.md).

| | |
| --- | --- |
| Function | `rm::sel::ExchangeEnvelope::propose()` in [src/selection_exchange.h](../../src/selection_exchange.h) |
| Refers to | [`rm::sel::ExchangeEnvelope::build()`](rm__sel__ExchangeEnvelope__build.md), [`rm::sel::ExchangeLaw::score()`](rm__sel__ExchangeLaw__score.md) |
| Referred to by | [`rm::sel::ExchangeEnvelope::build()`](rm__sel__ExchangeEnvelope__build.md) |
| Name also occurs in | `.z_unit_rank()`, `src/selection_exchange.h` |

## Model and estimand of the accepted cell mixture

A cell with coefficient $`a`$ has feasible set $`F`$ inside envelope
$`D`$. Sample with joint density proportional to
$`a\phi_I(z)1(z\in D)`$ and accept exactly on $`F`$.

## Derivation

**Step 1.** Choose the cell by its integrated envelope mass. Conditional on it,
a standard Gaussian draw restricted to $`D`$ divides by that
region's probability, cancelling the same factor in the cell mass.

**Step 2.** For `h` positive, retain the independent orthogonal complement of
`dot`. Draw `x` above $`h`$ by a shifted exponential of rate
$`r=(h+\sqrt{h^2+4})/2`$ and accept with
$`\exp[-(x-r)^2/2]`$. The resulting kernel is

```math
r\exp[-r(x-h)-(x-r)^2/2]\propto\exp(-x^2/2).
```

**Step 3.** Replace `dot` by `x` along the unit direction. Reject if any `mark`
fails. Summing $`a1(z\in F)`$ over cells recovers the scaled
product weight, hence the same accepted residual as direct rejection.

## What must not change

Return the original [`ExchangeLaw::score()`](rm__sel__ExchangeLaw__score.md). Overlapping feasible cells
add their coefficients, so a draw must retain its sampled cell.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-exchange.R`
* `tests/testthat/test-corrected-sampler.R`
* `maths/checks/selection-exchange.py`
