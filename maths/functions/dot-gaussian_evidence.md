<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian evidence conditional on heterogeneity

Integrate the location coefficients of one model state.

| | |
| --- | --- |
| Function | `.gaussian_evidence()` in [R/evidence.R](../../R/evidence.R) |
| Refers to | none |
| Referred to by | [`.gaussian_state_log_evidence()`](dot-gaussian_state_log_evidence.md), [`.integrate_heterogeneity()`](dot-integrate_heterogeneity.md) |
| Name also occurs in | `.gaussian_state_log_evidence()` |

## Model and estimand of the coefficient integral

Given $`\tau`$, let $`y\mid\beta\sim N(X\beta,D^2)`$ with
$`D_{ii}=\sqrt{\mathrm{se}_i^2+\tau^2}`$. Independent normal and point
priors give $`\beta=m+Sz`$, with `means` $`m`$, one scaled unit
column in $`S`$ per uncertain coefficient and $`z\sim N_k(0,I)`$.
The returned function evaluates $`\log p(y\mid\tau)`$.

## Derivation

**Step 1.** `residual` is $`y-Xm`$, `loading` is $`XS`$. Set
$`b=D^{-1}(y-Xm)`$, $`U=D^{-1}XS`$ (`u`).
Standardizing the observations contributes $`-\sum_i\log D_{ii}`$.

**Step 2.** With $`A=I+U^\top U`$ and `center` $`c=A^{-1}U^\top b`$, expand

```math
\|b-Uz\|^2+\|z\|^2=(z-c)^\top A(z-c)+\|b-Uc\|^2+\|c\|^2.
```

**Step 3.** Integrating the first term in the exponent supplies
$`(2\pi)^{k/2}|A|^{-1/2}`$. The prior constant cancels the power
of $`2\pi`$. With `factor` $`R^\top R=A`$ and `rss` the last
two squared norms, the log density is

```math
-\tfrac12(n\log(2\pi)+\mathrm{rss})-\sum_i\log D_{ii}-\sum_j\log R_{jj}.
```

## What must not change

Points shift the mean without contributing integration axes. With no
free coefficients the normalized independent log densities suffice.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-sampling-graph.R` and `tests/testthat/test-evidence.R`
