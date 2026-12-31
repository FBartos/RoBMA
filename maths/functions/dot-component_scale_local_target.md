<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Local shares of a shared component scale

Selects a total or share for scalar tests and prior plots when several blocks use one scale root.

| | |
| --- | --- |
| Function | `.component_scale_local_target()` in [R/hypothesis-allocation.R](../../R/hypothesis-allocation.R) |
| Refers to | [`.allocation_share()`](dot-allocation_share.md), [`.scale_target()`](dot-scale_target.md) |
| Referred to by | none |
| Name also occurs in | `.random_prior()`, `.scalar_quantity()` |

## Model and estimand of a component root share

For a component scale $`T`$ divided among blocks as
$`V_j=T^2 W_j`$, with independent Dirichlet vector $`W`$, the target
is $`V_j/\sum_k V_k=W_j`$ given $`T>0`$. The total SD is $`T`$.

## Derivation

**Step 1.** With inclusion probability `m_r` and positive probabilities under the
alternative and null, the defining probability is

```math
P(T>0)=m_r p_{\rm on}+(1-m_r)p_{\rm off}.
```

**Step 2.** A positive probability leaves the independent beta margin from
[`.allocation_share()`](dot-allocation_share.md) unchanged. Restrict posterior rows by the actual
positive-root event. Otherwise return no share cases.

**Step 3.** For totals use [`.scale_target()`](dot-scale_target.md) for this root and square for variance.

## What must not change

Root inclusion and root positivity can differ. Never pool unrelated scales.

## Decisions

None recorded

## Checks

* `tests/testthat/test-hypothesis-allocations.R`
