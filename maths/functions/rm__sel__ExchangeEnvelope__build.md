<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Half-space envelope for rare publication events

Constructs a mixture for [`ExchangeEnvelope::propose()`](rm__sel__ExchangeEnvelope__propose.md).

| | |
| --- | --- |
| Function | `rm::sel::ExchangeEnvelope::build()` in [src/selection_exchange.h](../../src/selection_exchange.h) |
| Refers to | [`rm::sel::ExchangeEnvelope::propose()`](rm__sel__ExchangeEnvelope__propose.md), [`rm::sel::ExchangeLaw::propose()`](rm__sel__ExchangeLaw__propose.md) |
| Referred to by | [`rm::sel::ExchangeEnvelope::propose()`](rm__sel__ExchangeEnvelope__propose.md) |
| Name also occurs in | `.beta_product_nodes()`, `src/projection.h`, `src/selection_event.h`, `src/selection_exchange.h`, `src/selection_integrals.cpp`, `src/selection_jags.cpp`, `src/selection_r.cpp`, `src/selection_types.h` |

## Model and estimand of the rejection envelope

For the selected residual of [`ExchangeLaw::propose()`](rm__sel__ExchangeLaw__propose.md) let $`w`$ be
each row's weight divided by its maximum. The envelope must dominate
$`\phi_I(z)\prod_i w_i(z)`$ pointwise.

## Derivation

1. Accept a monotone sequence or one falling then rising in bin order.
   Start at `minimum`. Each positive adjacent difference `step` adds
   its magnitude above the cut and each negative difference adds its
   magnitude below it. On either side of the minimum these increments
   telescope to the bin value.
2. Expand the product. A `Cell` has coefficient $`a`$ (`mass` before
   truncation) equal to the product of the chosen terms and constraints
   $`A_i z\ge b_i`$. Here $`A_i`$ is the signed row of `L` and
   $`b_i`$ is `cut`, the signed distance from the mean. `mark` stores
   the side and index. The minimum adds no constraint.
3. Sum constraints violated at zero with factors
   $`b_i/\|A_i\|^2`$ (`scale`). Normalize both sides by the norm of
   the resulting vector. Every feasible point satisfies the weaker
   $`d^\top z\ge h`$ for `direction` $`d`$ and `threshold` $`h`$.
   Without such constraints use the entire space.
4. The integral of each envelope term is $`a\Phi(-h)`$ for a unit
   direction, or $`a`$ without truncation. Store prefix sums in
   `cumulative`. Decline an unsupported shape, excessive cell count,
   invalid direction or insufficient total mass before drawing.

## What must not change

A containing half-space is only a proposal. Check the original
intersection, including constraints satisfied at zero.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-exchange.R`
* `tests/testthat/test-corrected-sampler.R`
* `maths/checks/selection-exchange.py`
