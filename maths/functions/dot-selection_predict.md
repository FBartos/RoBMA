<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint selected prediction

Generates a new publication event for unadjusted latent and response prediction.

| | |
| --- | --- |
| Function | `.selection_predict()` in [R/predict.R](../../R/predict.R) |
| Refers to | [`.linked_effects()`](dot-linked_effects.md), [`.reconstruct_selection()`](dot-reconstruct_selection.md), [`.selected_joint_rng()`](dot-selected_joint_rng.md) |
| Referred to by | [`.selected_joint_rng()`](dot-selected_joint_rng.md), [`predict.brma()`](predict.brma.md) |
| Name also occurs in | `.prediction_draws()` |

## Model and estimand of published replications

Conditional on retained context $`H`$, let $`P_H=N(c,G+V)`$ be the
preselection response law. The published law is

```math
dP_H^*(y)=\frac{W(y)\,dP_H(y)}{\int W(v)\,dP_H(v)}.
```

Here $`W`$ multiplies eligible row weights or the weights of the best
eligible results within declared publication groups.

## Derivation

1. Rebuild kernels and publication groups at the prediction design.
   Generate conditioned sources jointly before weighting. Integrated
   dependencies must respect best-result groups.
2. Marginal prediction uses fresh sources. At estimate depth draw
   fitted truth and hold it fixed for replication. Cluster depth retains
   only the fitted cluster, with a new within-cluster source. New rows of
   fitted groups hold the draws of [`.linked_effects()`](dot-linked_effects.md) fixed in the same way.
3. Add a conditioned sampling error to `center` or include `V` in
   the covariance. Pass this law to [`.selected_joint_rng()`](dot-selected_joint_rng.md). If all
   sources are fixed the positive weight cancels. Return the response
   or reconstruct latent terms using [`.reconstruct_selection()`](dot-reconstruct_selection.md).

## What must not change

Publication groups and covariance blocks have different roles. Conditioned
sources can link groups. Do not copy fitted sampling errors into replications.

## Decisions

* `2026-12-31-groups-in-new-data`
* `2027-01-01-unknown-labels-are-new-groups`

## Checks

* `tests/testthat/test-selection-predictions.R`
* `tests/testthat/test-prediction-parity.R`
