<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The independent selected JAGS rows

Scores the observations in a `drmunisel` node at fixed graph parents.

| | |
| --- | --- |
| Function | `UniSelected::logDensity()` in [src/selection_jags.cpp](../../src/selection_jags.cpp) |
| Refers to | [`.observation_code()`](dot-observation_code.md), [`.selection_graph()`](dot-selection_graph.md), [`uni_active_normalizer()`](uni_active_normalizer.md) |
| Referred to by | [`uni_active_normalizer()`](uni_active_normalizer.md) |
| Name also occurs in | `src/mv_postfit.cpp`, `src/selection_jags.cpp` |

## Model and estimand of the independent selected JAGS rows

[`.observation_code()`](dot-observation_code.md) and the independent product route of [`.selection_graph()`](dot-selection_graph.md)
sign outcomes and locations together, retaining unsigned SEs and observed
bin indices. Given retained effects, row $`i`$ has oriented outcome `x`,
normal mean $`m_i`$ (`loc`) and precision
$`p_i`$ (`prec`) before publication. With weight $`h_i`$ and
$`Z_i=E[h_i(X_i)]`$, return the log of the product of normalized
densities raised to case powers $`a_i`$ (`power`).

## Derivation

**Step 1.** The orientation has absolute Jacobian one. Standardizing the residual
`d` contributes $`\sqrt{p_i}`$. `reg` indexes `w` for the observed
bin. [`uni_active_normalizer()`](uni_active_normalizer.md) integrates the same steps.

```math
\ell=\sum_i a_i\left[\tfrac12(\log p_i-\log(2\pi)-p_i d_i^2)+\log h_i(x_i)-\log Z_i\right].
```

**Step 2.** For exempt or constant steps the last two terms cancel. Skip zero
powers before taking logs. A zero observed weight gives zero likelihood
for an eligible row with positive power.

**Step 3.** For unit powers `LogProduct` collects precision and normalizer products.
If a normalizer is tiny, sum log bin masses `lt` by subtracting their
maximum before exponentiating and adding it back after taking the log.

## What must not change

A power multiplies the whole contribution. Retained cluster effects enter
`loc` and stay fixed during normalization.

## Decisions

None recorded

## Checks

* `tests/testthat/test-mv-fastpaths.R`
* `tests/testthat/test-selection-target.R`
* `tests/testthat/test-maths-native-selection.R`
