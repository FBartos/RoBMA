<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The selection proposal score

Adapts the proposal normalizer of [`Event::proposal()`](rm__sel__Event__proposal.md) to the BayesTools sampler.

| | |
| --- | --- |
| Function | `rm_eval_selection_proposal()` in [src/selection_jags.cpp](../../src/selection_jags.cpp) |
| Refers to | [`Selected::logDensity()`](Selected__logDensity.md), [`rm::sel::Event::evaluate()`](rm__sel__Event__evaluate.md), [`rm::sel::Event::proposal()`](rm__sel__Event__proposal.md), [`rm::sel::exchange_correction()`](rm__sel__exchange_correction.md) |
| Referred to by | [`rm::sel::exchange_correction()`](rm__sel__exchange_correction.md) |
| Name also occurs in | `src/paired.cpp`, `src/selection_exchange.h`, `src/selection_jags.cpp`, `src/surrogate.h` |

## Model and estimand of the selection proposal score

For the selected Gaussian block in [`Selected::logDensity()`](Selected__logDensity.md), the proposal
hook returns a log score with the same observation density and weight
but a possibly approximate normalizer $`\widetilde Z`$. BayesTools
`eval_likelihood()` supplies the child value, graph parents and grid.

## Derivation

**Step 1.** Recover the mean, total covariance and event from `parents`. The extra
parents in the conditioned case give the retained-error construction
in [`Event::evaluate()`](rm__sel__Event__evaluate.md). Use the same candidate parameters $`a,C`$.

**Step 2.** Pass the grid spacings and rule budget to `Event::proposal_logpdf()`.
Replacing only the normalizer gives `out_log_density`

```math
\log\phi_S(y-m)+\log H(y)-\log\widetilde Z(a,C).
```

**Step 3.** An exact bypass uses $`\widetilde Z=Z`$. Otherwise round inputs and
limit the integration rules. A nonfinite result or caught domain or
runtime error sets $`\log\widetilde Z=0`$ for that event and leaves
`used_surrogate` set.

**Step 4.** For a paired evaluation, pass both unrounded endpoints to
[`exchange_correction()`](rm__sel__exchange_correction.md) if either used the surrogate. Otherwise
both log scores are exact and the correction is zero.

## What must not change

The proposal approximation requires target correction. Never use it
as the fitted likelihood.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-exchange.R`
* `tests/testthat/test-corrected-sampler.R`
* `tests/testthat/test-mv-fastpaths.R`
