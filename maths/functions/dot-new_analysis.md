<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Inclusion events in the posterior sample

Attach the publication event to the other fitted gates.

| | |
| --- | --- |
| Function | `.new_analysis()` in [R/fit.R](../../R/fit.R) |
| Refers to | none |
| Referred to by | [`.fit_request()`](dot-fit_request.md), [`.log_evidence()`](dot-log_evidence.md), [`update.brma()`](update.brma.md) |
| Name also occurs in | `.fit_assessment()`, `.fit_request()`, `.same_population()`, `update.brma()` |

## Model and estimand of the bias inclusion indicator

Given draw $`s`$ with mechanism index $`j_s`$, bias inclusion is
$`I_s=1\{j_s\in A\}`$ for the declared alternative set $`A`$.
The empirical inclusion probability is $`\sum_s I_s/S`$.

## Derivation

Read the joint population via `BayesTools::bt_samples()` and align the
events with `BayesTools::bt_sample_info()`. Index `bias$alternative`
with `bias_indicator` to store the event alongside the model gates.

## What must not change

Membership follows the branch declaration even when a slope equals zero.

## Decisions

None recorded

## Checks

`tests/testthat/test-milestone6-product-bridge.R`
