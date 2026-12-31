<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# GLS leverage and internally standardized residuals

Used by `hatvalues.brma()` and `rstandard.brma()` on Gaussian fits.

| | |
| --- | --- |
| Function | `.gls_geometry()` in [R/influence.R](../../R/influence.R) |
| Refers to | [`.rank_one_terms()`](dot-rank_one_terms.md) |
| Referred to by | [`.vif_draws()`](dot-vif_draws.md), [`influence.brma()`](influence.brma.md), [`residuals.brma()`](residuals.brma.md), [`rm_mv_gls_geometry()`](rm_mv_gls_geometry.md) |
| Name also occurs in | `hatvalues.brma()`, `rstandard.brma()` |

## Model and estimand of posterior projection diagnostics

For each draw, $`Y\sim N(B\beta,M)`$ with design basis $`B`$ of the
fitted moderators and applicable bias slopes. For known sampling
covariance $`V`$, $`M=V+\sum_h a_h D_h K_h D_h`$ where `weights` $`a_h`$
combine kernels and `owner` selects diagonal scale multipliers $`D_h`$.
Otherwise write $`C_{ij}=\rho\tau_i\tau_j 1[g_i=g_j]`$ and
$`d_i=se_i^2+(1-\rho)\tau_i^2`$, taking $`\rho=0`$ without clusters.
Then $`M=C+\mathrm{diag}(d)`$. Fitting uses precision
$`P=[C+\mathrm{diag}(d_i/w_i)]^{-1}`$ for powers $`w_i`$, or $`M^{-1}`$ with known V.
Report posterior means of leverage and of the residual, its SD and
their ratio, each computed separately at the requested depth.

## Derivation

**Step 1.** Minimize $`(y-Bb)^\top P(y-Bb)`$. For $`R^\top R=P`$ take `Q`
spanning $`RB`$. The projection onto fitted values is

```math
H=B(B^\top PB)^{-1}B^\top P=R^{-1}QQ^\top R.
```

Thus `X` and `PX` can be $`R^{-1}Q`$ and $`R^\top Q`$. Their row
inner products give leverage. For `rank_one` use the precision
in [`.rank_one_terms()`](dot-rank_one_terms.md) and normalize $`B,PB`$ by the same right
inverse Cholesky factor of $`B^\top PB`$.

**Step 2.** Start with $`A=I-H`$. Subtracting the fitted cluster prediction
$`CPAy`$ replaces $`A`$ by $`(I-CP)A`$. Removing all fitted random
effects instead leaves $`V_f P A`$, where $`V_f=V`$ for known sampling
covariance and $`\mathrm{diag}(se_i^2/w_i)`$ otherwise. For independent
rows the multiplier reduces to $`se_i^2/d_i`$.

**Step 3.** For the chosen transform, `residual` is $`Ay`$ and `v` is
$`\mathrm{diag}(AMA^\top)`$. With $`P=M^{-1}`$ the marginal covariance
simplifies to $`M-XX^\top`$ and at estimate depth to
$`VPV-(V\,PX)(V\,PX)^\top`$. These identities also apply in the native route.

**Step 4.** Accumulate `totals` including each ratio $`(Ay)_i/\sqrt{v_i}`$,
undefined for exact zero variance. Divide by the selected draw count.
If the columns of $`V`$ lie in the fitted span, $`B^\top P(I-H)=0`$
implies $`VP(I-H)=0`$ at estimate depth. The rank-one path can
miss this zero and return a finite ratio or reject the variance.

## What must not change

Keep the observation covariance in the sandwich even with fitting powers.
Use the design of each draw. A whitened projection alone gives different coordinates.

## Decisions

None recorded

## Checks

* `tests/testthat/test-influence.R`
* `tests/testthat/test-phase-ab-regressions.R`
