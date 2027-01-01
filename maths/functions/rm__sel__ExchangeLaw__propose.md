<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Direct draw from a selected Gaussian block

One rejection attempt for [`exchange_correction()`](rm__sel__exchange_correction.md).

| | |
| --- | --- |
| Function | `rm::sel::ExchangeLaw::propose()` in [src/selection_exchange.h](../../src/selection_exchange.h) |
| Refers to | [`rm::sel::ExchangeLaw::score()`](rm__sel__ExchangeLaw__score.md), [`rm::sel::exchange_correction()`](rm__sel__exchange_correction.md) |
| Referred to by | [`rm::sel::ExchangeEnvelope::build()`](rm__sel__ExchangeEnvelope__build.md) |
| Name also occurs in | `.z_unit_rank()`, `src/selection_exchange.h` |

## Model and estimand of the selected residual

Given original mean $`m`$ and covariance $`C=LL^\top`$, the required
density in residual coordinates is $`p(z)=\phi_I(z)H(z)/Z`$, where
$`H`$ is the product in [`ExchangeLaw::score()`](rm__sel__ExchangeLaw__score.md) and $`Z=E_{\phi_I}H`$.

## Derivation

1. In $`y=m+Lz`$, the Jacobian $`|\det L|`$ cancels the normal
   determinant. Draw independent standard normals in row order.
2. With `top` equal to the largest weight and $`d`$ eligible rows,
   compare a single uniform `u` to $`H(z)/\mathrm{top}^d`$. Each
   factor of `p` is at most one, so a failed prefix cannot recover.
3. The acceptance probability is $`Z/\mathrm{top}^d`$. Dividing the
   accepted joint density by this probability gives the required law.
   Return the sum of unscaled log weights in `score`.

## What must not change

Use the chain RNG and the full covariance even if the proposal used
rounded moments. The uniform is shared by the entire product.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-exchange.R`
* `tests/testthat/test-corrected-sampler.R`
* `maths/checks/selection-exchange.py`
