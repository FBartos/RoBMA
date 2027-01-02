<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian interval log probability

Used in selected prediction and joint simulation.

| | |
| --- | --- |
| Function | `.log_interval_mass()` in [R/influence.R](../../R/influence.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.box_envelope()`, `.factor_envelope()`, `.publication_intervals()`, `.publication_tilt()`, `.publication_tilt_nested()`, `.selected_prediction()` |

## Model and estimand of a normal interval

For $`Z\sim N(0,1)`$ return $`\log P(l<Z<h)`$.

## Derivation

Reflect to $`(-h,-l)`$ when $`l>0`$, then factor the larger CDF out
of the difference to obtain $`b+\log[-\mathrm{expm1}(a-b)]`$ for
larger and smaller log CDFs $`b`$ and $`a`$.

## What must not change

Empty intervals have log mass $`-\infty`$.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selected-joint-rng.R`
