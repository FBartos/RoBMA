<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Effects of fitted groups at new rows

Draws the contributions of fitted groups to `predict(newdata = )` in models
with random formulas.

| | |
| --- | --- |
| Function | `.linked_effects()` in [R/predict-groups.R](../../R/predict-groups.R) |
| Refers to | [`.prediction_random()`](dot-prediction_random.md) |
| Referred to by | [`.prediction_random()`](dot-prediction_random.md), [`.selection_predict()`](dot-selection_predict.md), [`predict.brma()`](predict.brma.md) |
| Name also occurs in | `.prediction_draws()`, `.selection_predict()` |

## Model and estimand of linked rows

At a posterior draw let the contributions of block $`j`$ at the fitted
rows $`f`$ and the new rows $`*`$ be jointly $`N(0,D_jM_jD_j)`$
as in [`.prediction_random()`](dot-prediction_random.md). The target is the law of
$`u_*=\sum_j u_{j*}`$ given the fitted estimates $`y=c+\sum_j u_{jf}+e`$,
$`e\sim N(0,V)`$. Without a known covariance, a row whose group is new has no part here. With a
known group covariance $`R`$ the part of a group without fitted rows is
$`R_{*f}R_{ff}^{-1}`$ times the coefficients of the fitted groups. For a
singular $`R_{ff}`$ the inverse is the pseudoinverse.

## Derivation

**Step 1.** Blocks retained by a selection model or sampled with the clusters are
known at the fitted rows and belong to $`c`$. For the others put
$`r=y-c`$, $`G=\sum_j \mathrm{Cov}(u_{jf})`$ and
$`C=\sum_j \mathrm{Cov}(u_{j*},u_{jf})`$. Selection weights and
normalizers depend on $`y`$ and $`c`$ alone and cancel.

**Step 2.** Draw $`(u'_f,u'_*)`$ from the joint prior and $`e'\sim N(0,V)`$. Then

```math
u_*=u'_*+C(G+V)^{-1}(r-u'_f-e')
```

has mean $`C(G+V)^{-1}r`$ and covariance
$`\mathrm{Var}(u_*)-C(G+V)^{-1}C^T`$, the Gaussian conditional law.
`C_rm_mv_block_score` solves the system in each independent set of rows.

**Step 3.** A known block has $`r=u_{jf}`$ and $`V=0`$. With one effect per group
the new contribution is that of a fitted row times the ratio of their
SDs. Otherwise use the pseudoinverse of $`M_{j,ff}`$, which
keeps the uncertainty of coefficients that the fitted rows do not identify.

**Step 4.** With a known group covariance the coefficients of a group without fitted rows
are $`b_*=R_{*f}R_{ff}^{-1}b_f+w`$, where $`w`$ has group
covariance $`R_{**}-R_{*f}R_{ff}^{-1}R_{f*}`$ and is independent of the
fitted groups. `.joint_groups()` puts the first part here, and the caller
draws $`w`$ as a new effect. `.extend_groups()` takes an extended $`R`$. Its part for
the fitted groups must equal the fitted one, so their law does not change.

**Step 5.** Without sampling errors, $`V=0`$, use the pseudoinverse of $`G`$ if it is
singular. The residuals lie in its range.

## What must not change

Rows of one fitted group share one draw. The law of a row does not depend on the
other new rows. Coefficients that no fitted row informs keep their
prior. Condition on all integrated blocks
at the fitted rows, also on those without a new row.

## Decisions

2026-12-31-groups-in-new-data, 2027-01-01-extended-group-covariance,
2027-01-01-unknown-labels-are-new-groups

## Checks

* `tests/testthat/test-prediction-groups.R`
