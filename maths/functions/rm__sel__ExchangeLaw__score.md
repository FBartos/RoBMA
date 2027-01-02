<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Publication score at a shared residual

Evaluates the log weight for either endpoint in [`exchange_correction()`](rm__sel__exchange_correction.md).

| | |
| --- | --- |
| Function | `rm::sel::ExchangeLaw::score()` in [src/selection_exchange.h](../../src/selection_exchange.h) |
| Refers to | [`rm::sel::exchange_correction()`](rm__sel__exchange_correction.md) |
| Referred to by | [`rm::sel::ExchangeEnvelope::propose()`](rm__sel__ExchangeEnvelope__propose.md), [`rm::sel::ExchangeLaw::propose()`](rm__sel__ExchangeLaw__propose.md) |
| Name also occurs in | `.blup_draws()`, `.cluster_terms()`, `.covariance_shift()`, `.effect_scores()`, `.estimate_scores()`, `.event_part()`, `.joint_score()`, `.known_block_effects()`, `.mv_random_shifts()`, `.rank_one_conditional()`, `.reconstruct_selection()`, `.row_scores()`, `.sampling_scores()`, `.selection_cluster_score()`, `.selection_repetitions()`, `.set_scores()`, `.z_bin()`, `src/jeffreys.h`, `src/mv_postfit.cpp`, `src/paired.cpp`, `src/projection.h`, `src/selection_exchange.h`, `src/selection_jags.cpp`, `src/surrogate.h` |

## Model and estimand of the auxiliary score

At a fixed endpoint take $`Y=m+Lz`$, with `L` the lower Cholesky
factor of the full covariance. The product weight is $`H(z)`$.

## Derivation

1. In `interval` multiply the outcome by `event.sign` and count descending
   thresholds strictly above it. Use the sampling SE in each threshold.
2. Sum the original `log_weight` for the resulting bins over eligible
   rows only. A row outside `region` still enters later rows through `L`.

## What must not change

Compare both endpoints at the same residual. The rescaled rejection
weights have different constants at different endpoints.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-exchange.R`
* `tests/testthat/test-corrected-sampler.R`
