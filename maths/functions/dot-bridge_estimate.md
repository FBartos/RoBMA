<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Bind the fitted model to joint evidence estimation

Pass the domain likelihood, auxiliary status and publication states to BayesTools.

| | |
| --- | --- |
| Function | `.bridge_estimate()` in [R/evidence.R](../../R/evidence.R) |
| Refers to | [`.bias_bridge_coordinates()`](dot-bias_bridge_coordinates.md), [`.bridge_likelihood()`](dot-bridge_likelihood.md), [`.gaussian_state_log_evidence()`](dot-gaussian_state_log_evidence.md) |
| Referred to by | [`add_marglik.brma()`](add_marglik.brma.md), [`logml.brma()`](logml.brma.md) |
| Name also occurs in | `add_marglik.brma()` |

## Model and estimand of the bridge evidence

For discrete state $`j`$, free coordinates $`t`$ and their conditional
prior $`P_j`$, average the joint factor with the prior state masses

```math
Z=\sum_j p_j\int L_j(y\mid t)\,dP_j(t).
```

Case powers define the fitted factor. An improper prior leaves an arbitrary
multiplicative constant, which must cancel in an admissible comparison.

## Derivation

1. Use [`.bias_bridge_coordinates()`](dot-bias_bridge_coordinates.md) as `extra` for a single mechanism
   or per state under `discrete` with branch labels and log prior masses.
   The fitted model already declares its gates and mixtures.
2. List analytically integrated cluster auxiliaries in `integrated_auxiliary`.
   Keep the count effects and midpoint priors. For eligible Gaussian states
   without bias offer [`.gaussian_state_log_evidence()`](dot-gaussian_state_log_evidence.md) conditional on the
   proposed gates and components.
3. Pass `fit`, [`.bridge_likelihood()`](dot-bridge_likelihood.md), those declarations, seed and bridge
   controls to `BayesTools::bt_bridge()`. Retain the log result, bridge
   and diagnostics. Attach flat coefficient design columns for unit checks.

## What must not change

A fully fixed state needs just its normalized likelihood. A state-specific
integral excludes the prior probability of the state itself.

## Decisions

None recorded

## Checks

`tests/testthat/test-milestone6-product-bridge.R` and `tests/testthat/test-evidence.R`
