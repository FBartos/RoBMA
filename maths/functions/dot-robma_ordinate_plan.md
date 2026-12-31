<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional coordinates for a posterior density

[`.ordinate_plan()`](dot-ordinate_plan.md) and the scalar and ordered plans pass one record per
active draw to [`.ordinate_result()`](dot-ordinate_result.md) for hypotheses and plots.

| | |
| --- | --- |
| Function | `.robma_ordinate_plan()` in [R/density-control.R](../../R/density-control.R) |
| Refers to | [`.ordinate_plan()`](dot-ordinate_plan.md), [`.ordinate_result()`](dot-ordinate_result.md), [`.point_evidence()`](dot-point_evidence.md) |
| Referred to by | [`.merge_ordinate_plans()`](dot-merge_ordinate_plans.md), [`.ordinate_plan()`](dot-ordinate_plan.md), [`.scalar_plan()`](dot-scalar_plan.md) |
| Name also occurs in | `.merge_ordinate_plans()`, `.ordered_joint_tu_plan()`, `.ordered_joint_uv_zero_plan()`, `.ordered_share_chart_plan()`, `.ordinate_plan()`, `.scalar_plan()` |

## Model and estimand of a posterior ordinate

For posterior law proportional to the fitted data likelihood times the
declared prior, condition on the requested event $`E`$. Let $`C`$
select its continuous rows. The reported density of a scalar $`Y`$ is

```math
f(y\mid E)=\Pr(C\mid E)\,\mathrm{E}[f(y\mid H,C,E)\mid C,E],
```

where $`H`$ denotes the fixed nuisance coordinates. Atoms retain their
own probability mass outside this density.

## Derivation

**Step 1.** For a linear coordinate $`X=l^\top\beta`$ choose $`l^\top v=1`$.
Moving to $`\beta+v(x-X)`$ preserves $`H=\beta-vX`$.
Let $`K(x)`$ be the conditional likelihood times prior on the row
support. For inverse $`x=g(y)`$ the conditional density is

```math
\frac{K(g(y))|g'(y)|}{\int_{\rm lower}^{\rm upper} K(z)\,dz}.
```

**Step 2.** `BayesTools::bt_ordinate_plan()` receives `x`, bounds, `log_kernel`
or Normal parameters, invariant `nuisance`, `stratum` and `inverse`.
`BayesTools::bt_ordinate()` uses normalized rows for qCMDE. An IWMDE
contribution uses $`q(X)K(g(y))|g'(y)|/K(X)`$ for normalized proposal
$`q`$. Direct rows supply the final conditional log density for either
method. Log links request logistic integration, others tangent.

**Step 3.** For `two_sided_zero`, evaluate both limits and their mean on the same
rows. For each of the batch and between-chain variances compute

```math
V(D_+-D_-)=2V(D_+)+2V(D_-)-4V((D_++D_-)/2).
```

Use the larger variance for the paired standard error. [`.ordinate_result()`](dot-ordinate_result.md)
refuses a side with no finite terms opposite a positive limit, or a gap
exceeding both 3.5 paired standard errors and 2% of the larger limit.
Otherwise it reports the paired mean.

## What must not change

Normalize in the sampled coordinate. Curve checks use `display` before
outer transformations. For scalar tests [`.point_evidence()`](dot-point_evidence.md) can still
apply a multiplier, log or square Jacobian.

## Decisions

None recorded

## Checks

`tests/testthat/test-density.R` and `tests/testthat/test-ordered-levels.R`.
