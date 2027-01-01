<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Term inclusion from a spike prior

| | |
| --- | --- |
| Function | `.take_spikes()` in [R/request.R](../../R/request.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.resolve()`, `.scale_plan()`, `.split_spike()` |

## Model and estimand of the term spike

For one term use $`(1-p)\delta_0+pF`$ with the same inclusion
indicator for all its coefficients. Single-model results average
over this indicator.

## Derivation

1. `.mark_spike()` passes the law to `BayesTools::bt_spike_gate()`
   and its inclusion probability to `BayesTools::bt_gate_mean()`
   for the marginal `p`. `.mark_spikes()` applies this by declaration.
2. After term assignment give the active law weight `p` and the
   zero null weight `1-p`. At either endpoint retain only the
   certain law. `.split_spike()` applies the same steps to a scalar.

## Decisions

None recorded

## Checks

`tests/testthat/test-restored-behaviour.R`.
