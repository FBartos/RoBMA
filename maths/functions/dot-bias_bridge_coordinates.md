<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Recover prior-scale publication draws

Select posterior coordinates for one active publication mechanism.

| | |
| --- | --- |
| Function | `.bias_bridge_coordinates()` in [R/evidence.R](../../R/evidence.R) |
| Refers to | [`.bias_branch_spec()`](dot-bias_branch_spec.md) |
| Referred to by | [`.bridge_estimate()`](dot-bridge_estimate.md) |
| Name also occurs in | `.bridge_estimate()` |

## Model and estimand of the bridge input coordinates

Under [`.bias_branch_spec()`](dot-bias_branch_spec.md) the target sample consists of the active slope,
independent weight coordinates, or independent beta ratios, in chain order.

## Derivation

1. For cumulative weights use monitored ratio logits from `chains_raw`
   whenever available. They are required if $`\min_k\alpha_k<0.5`$.
   Otherwise recover ratios from consecutive positive local weights,
   selecting one representative per bin via `plan$local`.
2. For independent weights omit the unit reference and take
   $`\log\omega_j`$ only for log-weight priors.
3. A monitored logit $`z`$ of a ratio $`r`$ has
   $`dr/dz=r(1-r)`$. `BayesTools::bt_bridge()` receives that designation
   and the beta law. A prior specified on log weight is already in its
   integration coordinate.

## What must not change

Avoid recovering extreme logits from rounded probabilities. Keep constants
outside the proposal covariance.

## Decisions

None recorded

## Checks

`tests/testthat/test-milestone6-product-bridge.R`
