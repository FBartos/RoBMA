<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional coordinates for a posterior density

`.ordinate_plan()` and the scalar and ordered plans pass one record per
active draw to `.ordinate_result()` for hypotheses and plots.

| | |
| --- | --- |
| Function | `.robma_ordinate_plan()` in [R/density-control.R](../../R/density-control.R) |
| Refers to | none |
| Referred to by | [`.merge_ordinate_plans()`](dot-merge_ordinate_plans.md) |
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

## What must not change

`display` is on the reported scale. Normalization uses the original
coordinate. Preserve the two limits when `two_sided_zero` is set.

## Decisions

None recorded

## Checks

`tests/testthat/test-density.R` and `tests/testthat/test-ordered-levels.R`.
