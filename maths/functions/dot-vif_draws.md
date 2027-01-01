<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Generalized variance inflation by posterior draw

`vif.brma()` summarizes the fitted GLS design of each model member.

| | |
| --- | --- |
| Function | `.vif_draws()` in [R/influence.R](../../R/influence.R) |
| Refers to | [`.gls_geometry()`](dot-gls_geometry.md), [`rm_mv_vif()`](rm_mv_vif.md) |
| Referred to by | [`rm_mv_vif()`](rm_mv_vif.md) |
| Name also occurs in | `vif.brma()` |

## Model and estimand of term inflation

With fitting precision $`P=R^\top R`$ from [`.gls_geometry()`](dot-gls_geometry.md), let
$`T`$ be a term's whitened columns, $`I`$ the estimated intercept span
and $`N`$ the span of all other whitened columns including $`I`$.
For orthogonal projector $`\Pi_A`$ define $`G_A=T^\top(1-\Pi_A)T`$,
where $`1`$ denotes the identity. Report the posterior means of
$`|G_I|/|G_N|`$ and its $`1/(2d)`$ power separately for a term of $`d`$
columns. `.design_classes()` retains all fitted moderators even when
their inclusion gates are closed. PET and PEESE enter only their own
classes, so their averages condition on class membership.

## Derivation

1. `.vif_plan()` finds independent nuisance columns before whitening.
   Omit an intercept fixed at zero with no null prior. Rank loss within
   the term given the intercept makes the diagnostic unavailable.
   Shared directions with other terms give infinite inflation.
2. Eliminating nuisance coefficients from the GLS normal equations
   leaves information $`G_N`$, so the determinant of coefficient covariance
   grows by $`|G_I|/|G_N|`$. [`rm_mv_vif()`](rm_mv_vif.md) uses the selected, intercept
   and other columns with the draw's covariance. Equal spans give one.
3. `vif.brma()` computes `adjusted` before averaging and takes requested
   quantiles of `gvif`. The optional Pearson correlation of displayed
   location draws uses the full posterior separately.

## What must not change

Keep infinite values. Exclude draws without the relevant bias column
only from summaries of that column.

## Decisions

`2026-10-26-vif-averages-over-posterior-draws`

## Checks

* `tests/testthat/test-influence.R`
