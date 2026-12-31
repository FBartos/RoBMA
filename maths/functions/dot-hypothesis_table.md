<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Populations and orientation of hypothesis tables

| | |
| --- | --- |
| Function | `.hypothesis_table()` in [R/hypothesis.R](../../R/hypothesis.R) |
| Refers to | [`.hypothesis_source()`](dot-hypothesis_source.md) |
| Referred to by | none |
| Name also occurs in | `.scalar_hypothesis()`, `hypothesis.brma()`, `hypothesis.marginal_means.brma()` |

## Model and estimand of the reported Bayes factor

Each statement compares the two models defined by [`.hypothesis_source()`](dot-hypothesis_source.md).
Fitted and marginal tests default to the inclusion event of the contrast.
Averaged tests, single-model spike mixtures and standalone samples retain
all defined states. For canonical log evidence $`b=\log BF_{10}`$,
the displayed result is $`\exp(s b)`$ or $`s b`$ on the log scale,
where $`s=-1`$ for `BF01` and $`s=1`$ otherwise.

## Derivation

1. Resolve `conditional` before building a common source. Marginal tests
   inherit the stored density method and controls unless overridden.
   Standalone draws admit KDE and the Normal approximation.
2. `.factor_hypotheses()` substitutes each factor cell for the whole
   term. Run one comparison per cell, retaining an unavailable row for
   an untestable structural reference.
3. Pass the tests and pairs in statement order to
   `BayesTools::bt_hypothesis_table()` with the conditioning, orientation,
   log and detail flags. Display changes leave canonical evidence intact.

## Decisions

None recorded

## Checks

`tests/testthat/test-marginal-method.R` and `tests/testthat/test-region-precision.R`
