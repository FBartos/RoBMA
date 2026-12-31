<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint factor at a bridge proposal

Return a batch callback and its one-row equivalent via `.bridge_callback()`.

| | |
| --- | --- |
| Function | `.bridge_likelihood()` in [R/evidence.R](../../R/evidence.R) |
| Refers to | [`.cluster_terms()`](dot-cluster_terms.md), [`.jeffreys_factor()`](dot-jeffreys_factor.md) |
| Referred to by | [`.bridge_estimate()`](dot-bridge_estimate.md) |
| Name also occurs in | `.bridge_estimate()` |

## Model and estimand of the domain part of the bridge target

At a proposed state and physical coordinates evaluate the fitted joint
log likelihood, integrating the ordinary Gaussian cluster effect when
applicable. For the Jeffreys SD law $`h/\tau`$ include $`\log h`$
because the bridge prior supplies only $`1/\tau`$.

## Derivation

1. Reconstruct local cumulative weights as $`\omega_k=\prod_{l<k}r_l`$
   or exponentiate proposed independent log weights. Expand through `map`.
   This evaluates a likelihood and adds no change-of-variable factor.
2. If `.integrated_cluster()` holds, sum [`.cluster_terms()`](dot-cluster_terms.md) over whole
   clusters. Otherwise `.joint_log_lik()` uses the proposal's count
   auxiliaries, retained selection coordinates or joint Gaussian covariance.
3. Add [`.jeffreys_factor()`](dot-jeffreys_factor.md) once where required. The callback uses `spec`
   and proposal rows, without borrowing latent values from stored draws.

## What must not change

No sum of estimate-deletion scores can replace a dependent joint factor.

## Decisions

`2026-10-26-weighted-cluster-loo`

## Checks

`tests/testthat/test-evidence.R` and `tests/testthat/test-jeffreys.R`
