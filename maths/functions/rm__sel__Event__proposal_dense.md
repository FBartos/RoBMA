<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Fixed dense rule for a proposal

Final integration route of `Event::proposal_integral()`.

| | |
| --- | --- |
| Function | `rm::sel::Event::proposal_dense()` in [src/selection_integrals.cpp](../../src/selection_integrals.cpp) |
| Refers to | [`rm::sel::Event::dense()`](rm__sel__Event__dense.md), [`rm::sel::Event::sequence()`](rm__sel__Event__sequence.md), [`rm::sel::paths::sum()`](rm__sel__paths__sum.md) |
| Referred to by | [`rm::sel::Event::proposal()`](rm__sel__Event__proposal.md), [`rm::sel::Event::sequence()`](rm__sel__Event__sequence.md), [`rm::sel::paths::sum()`](rm__sel__paths__sum.md) |
| Name also occurs in | `src/selection_event.h`, `src/selection_integrals.cpp`, `src/selection_paths.h` |

## Model and estimand of the dense proposal approximation

For a Gaussian candidate at proposal grid coordinates, approximate
$`\log E[H(X)]`$ by integrating the unshifted sequential contribution
$`f`$ of [`Event::sequence()`](rm__sel__Event__sequence.md), with the [`Event::dense()`](rm__sel__Event__dense.md) expansion for best.

## Derivation

**Step 1.** Change variables $`u_i=\Phi(z_i)`$, so $`du_i=\varphi(z_i)dz_i`$.
For a normal rule with nodes and weights $`(z_k,p_k)`$ the tensor sum is

```math
\sum_{k_1,\ldots,k_{n-1}} f(\Phi(z_{k_1}),\ldots,\Phi(z_{k_{n-1}}))\prod_{i=1}^{n-1}p_{k_i}.
```

`proposal_rule` selects within `max_rules` and a cost of
$`m^{n-1}`$ for $`m`$ nodes, checking interior probabilities.

**Step 2.** Without a rule, average 64 fixed shifted Halton points from
`proposal_points`, using [`paths::sum()`](rm__sel__paths__sum.md) when possible. Take the log
after summation. A negative best combination returns zero on log scale.

## What must not change

This work budget and the fixed points belong only to the corrected proposal.

## Decisions

None recorded

## Checks

* `tests/testthat/test-corrected-sampler.R`
