<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Sequential integration of a Gaussian product

Used by [`Event::dense()`](rm__sel__Event__dense.md) and [`Event::proposal_dense()`](rm__sel__Event__proposal_dense.md), also for best-rank threshold events.

| | |
| --- | --- |
| Function | `rm::sel::Event::sequence()` in [src/selection_integrals.cpp](../../src/selection_integrals.cpp) |
| Refers to | [`rm::sel::Event::dense()`](rm__sel__Event__dense.md), [`rm::sel::Event::proposal_dense()`](rm__sel__Event__proposal_dense.md) |
| Referred to by | [`rm::sel::Event::dense()`](rm__sel__Event__dense.md), [`rm::sel::Event::mixture()`](rm__sel__Event__mixture.md), [`rm::sel::Event::proposal_dense()`](rm__sel__Event__proposal_dense.md), [`rm::sel::paths::sum()`](rm__sel__paths__sum.md) |
| Name also occurs in | `src/selection_event.h`, `src/selection_exchange.h`, `src/selection_integrals.cpp`, `src/selection_paths.h` |

## Model and estimand of a sequential importance weight

Write the oriented candidate as $`X=s\mu+Lz`$, with independent
standard normal innovations. For product let $`a_i(X_i)`$ be the bin
weight. For a best threshold $`t`$ use $`\mathbf1_{r_i\ge t}`$.
Exempt rows have factor one. Estimate

```math
E\left[\prod_i a_i(X_i)\right]=\int\prod_i a_i(X_i)\varphi(z_i)\,dz.
```

## Derivation

**Step 1.** At a prefix of innovations set `m` to
$`s\mu_i+\sum_{j<i}L_{ij}z_j`$. For SD $`L_{ii}`$,
`total` is $`T_i=\sum_b a_{ib}p_{ib}`$ from conditional bin masses.
Draw with density $`q_i(z)=\varphi(z)a_i(m+L_{ii}z)/T_i`$.

**Step 2.** `draw` allocates a uniform to a bin with probability
$`a_{ib}p_{ib}/T_i`$. If $`v`$ is its remaining fraction from
the high end of standardized interval $`(l,h)`$, set

```math
z_i=\Phi^{-1}[\Phi(l)+(1-v)(\Phi(h)-\Phi(l))].
```

This gives $`|du/dz_i|=q_i(z_i)`$. Exempt innovations still affect
later rows. A zero pivot uses the deterministic bin.

**Step 3.** The triangular Jacobian cancels the drawn factors. Integrate the last
row directly. The resulting path contributes $`\prod_i T_i`$,
accumulated as `product` on the log scale. Zero total gives zero mass.

## What must not change

The row totals depend on the sampled prefix. Use the same threshold for all members of a best event.

## Decisions

None recorded

## Checks

* `tests/testthat/test-parity-review.R`
* `tests/testthat/test-maths-selection.R`
