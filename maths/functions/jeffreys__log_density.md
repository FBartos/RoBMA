<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional Jeffreys prior for the heterogeneity SD

Combines the trace and rank on the log scale for fitting and posterior calculations.

| | |
| --- | --- |
| Function | `jeffreys::log_density()` in [src/jeffreys.h](../../src/jeffreys.h) |
| Refers to | [`.jeffreys_factor()`](dot-jeffreys_factor.md) |
| Referred to by | [`.jeffreys_code()`](dot-jeffreys_code.md), [`.jeffreys_factor()`](dot-jeffreys_factor.md), [`.jeffreys_rank()`](dot-jeffreys_rank.md), [`jeffreys::clustered()`](jeffreys__clustered.md), [`rm_jeffreys()`](rm_jeffreys.md), [`rm_jeffreys_cov()`](rm_jeffreys_cov.md) |
| Name also occurs in | `.merge_ordinate_plans()`, `.ordered_joint_tu_plan()`, `.ordered_joint_uv_zero_plan()`, `.ordinate_plan()`, `.point_evidence()`, `.scalar_plan()`, `.selection_log_piece()`, `src/jeffreys.h`, `src/mv_postfit.cpp`, `src/selection_jags.cpp` |

## Model and estimand of the Jeffreys log density

Before selection, $`y\sim N(X\beta,M)`$, with $`M=V+T`$,
$`T=t^2 S`$ and known sampling covariance `V`. Holding the mean,
relative scales, shares and correlations fixed, use the square root
of the Fisher information for $`t>0`$. Choose the constant so that
$`t\,p(t)\to 1`$ at infinity. See [`.jeffreys_factor()`](dot-jeffreys_factor.md).

## Derivation

**Step 1.** For $`e=y-X\beta`$ the log likelihood is

```math
\ell=-\tfrac12[n\log(2\pi)+\log|M|+e^\top M^{-1}e].
```

With $`M'=2T/t`$, differentiating the determinant and inverse gives

```math
\ell'=(e^\top M^{-1}TM^{-1}e-\mathrm{tr}(M^{-1}T))/t.
```

**Step 2.** Whiten $`e`$ and diagonalize $`M^{-1/2}TM^{-1/2}`$. The score is
$`\sum_j \lambda_j(z_j^2-1)/t`$ for independent standard normals.
Since $`\mathrm{Var}(z_j^2)=2`$, information is
$`2\sum_j\lambda_j^2/t^2=2\,\mathrm{tr}[(M^{-1}T)^2]/t^2`$.

**Step 3.** Whiten instead by $`V+S`$ and diagonalize the resulting `S`.
Its eigenvalues $`s_j`$ give $`\lambda_j=t^2s_j/(1-s_j+t^2s_j)`$.
Exactly $`r=\mathrm{rank}(S)`$ approach one. Divide the information
square root by $`\sqrt{2r}`$. With `trace` summed over blocks,

```math
\log p(t)=\tfrac12\log(\mathrm{trace}/r)-\log t.
```

## What must not change

Use the current `rank`, including at a share boundary. The prior is improper.
With `t` set to one and scales already in `T`, this returns only $`\log h`$.

## Decisions

None recorded

## Checks

`maths/checks/jeffreys.wl` and `tests/testthat/test-maths-declared-priors.R`.
