<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Flat coefficients and powers of a normal likelihood

Checks the use of improper laws before the model is fitted.

| | |
| --- | --- |
| Function | `.check_improper()` in [R/jeffreys.R](../../R/jeffreys.R) |
| Refers to | [`.check_informed()`](dot-check_informed.md), [`.jeffreys_factor()`](dot-jeffreys_factor.md), [`.selection_propriety()`](dot-selection_propriety.md), [`.tail_index()`](dot-tail_index.md) |
| Referred to by | none |
| Name also occurs in | `.resolve()` |

## Model and estimand of posterior propriety

For normal estimates the one-parameter information of a location
coefficient is $`x^\top M^{-1}x`$, constant in that coefficient.
Use Lebesgue measure for each flat effect. With $`p`$ such effects,
the target is finiteness of the likelihood integral over them and the
remaining priors, including [`.jeffreys_factor()`](dot-jeffreys_factor.md) for a Jeffreys SD.

## Derivation

1. An arbitrary flat density constant survives a model comparison
   unless the same parameter and units occur on both sides. Exclude
   null switches on improper coordinates and unsupported prior types.
2. For independent rows with powered marginal normal densities,
   variance $`v_i+t^2d_i^2`$ and fixed positive relative scales,
   each density contributes order $`t^{-w_i}`$ at large SD $`t`$
   over effects of order $`t`$. Setting $`\beta=t b`$
   contributes the volume factor $`t^p`$.
3. Thus the tail needs the moment of order $`p-\sum_i w_i`$
   below `tau_tail` from [`.tail_index()`](dot-tail_index.md). If all deviations are
   conditioned on, powering the sampling density first gives
   a normal density with variance $`v_i/w_i`$ multiplied by
   $`(2\pi v_i)^{(1-w_i)/2}/\sqrt{w_i}`$. Adding the random
   variance on integration applies to this Gaussian factor alone.
   For independent product rows, power the entire selected density
   $`f(y_i\mid u)\omega_{k(y_i)}/Z_i(u)`$ before integrating
   retained effects $`u`$. Here $`Z_i(u)`$ is the conditional
   mean publication weight. Dependent candidates need a joint
   normalizer. Exempt rows retain their base density.
4. Check selection branches with [`.selection_propriety()`](dot-selection_propriety.md). For a
   Jeffreys SD require one always-present scale, no likelihood powers,
   and the residual variation checked by [`.check_informed()`](dot-check_informed.md).

## What must not change

These are screens. Uncertain tails produce warnings. The location prior
omits any determinant depending on other parameters.

## Decisions

None recorded

## Checks

`tests/testthat/test-jeffreys.R`.
