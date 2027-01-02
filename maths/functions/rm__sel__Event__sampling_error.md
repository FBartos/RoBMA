<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional realization of a retained sampling error

Reconstructs the sampling context for [`Event::evaluate()`](rm__sel__Event__evaluate.md).

| | |
| --- | --- |
| Function | `rm::sel::Event::sampling_error()` in [src/selection_integrals.cpp](../../src/selection_integrals.cpp) |
| Refers to | [`rm::sel::Event::evaluate()`](rm__sel__Event__evaluate.md) |
| Referred to by | [`.selection_latent()`](dot-selection_latent.md), [`Selected::logDensity()`](Selected__logDensity.md), [`rm::sel::Event::evaluate()`](rm__sel__Event__evaluate.md) |
| Name also occurs in | `src/selection_event.h`, `src/selection_integrals.cpp`, `src/selection_jags.cpp` |

## Model and estimand of the Gaussian conditional error

Before publication weighting let $`Y=m+e+u`$, where
$`e\sim N(0,V)`$ and $`u\sim N(0,K)`$ are independent. With
$`S=V+K`$ invertible, draw from the Gaussian conditional law

```math
e\mid y\sim N(VS^{-1}(y-m),\,V-VS^{-1}V).
```

## Derivation

**Step 1.** Transform the two halves of `a.innov` to independent copies
$`e_0,u_0`$. Set $`B=VS^{-1}`$. The covariance of
$`e_0-B(e_0+u_0)`$ with $`e_0+u_0`$ is $`V-BS=0`$.
Joint normality gives independence. Its covariance is

```math
V-BV-VB^\top+BSB^\top=V-VS^{-1}V.
```

**Step 2.** Add $`B(y-m)`$ to that residual. `total.solve` computes `delta`,
leaving the matrix product with `a.known_v`

```math
e_0+V\,\underbrace{S^{-1}(y-m-e_0-u_0)}_{\mathrm{delta}}.
```

## What must not change

Condition the entire sampling vector. Selection enters through the subsequent likelihood factor and can tilt the auxiliary normals.

## Decisions

None recorded

## Checks

* `maths/checks/selection-identities.wl`
* `tests/testthat/test-maths-selection.R`
* `tests/testthat/test-selection-cache.R`
