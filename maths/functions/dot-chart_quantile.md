<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Quantiles for weighted Gaussian contours

Inverts marginal predictive laws for funnels, regression and forest plots.

| | |
| --- | --- |
| Function | `.chart_quantile()` in [R/plots-funnel.R](../../R/plots-funnel.R) |
| Refers to | [`.mixture_intervals()`](dot-mixture_intervals.md) |
| Referred to by | [`.chart_conditioned()`](dot-chart_conditioned.md), [`.chart_forest()`](dot-chart_forest.md), [`rm_selected_chart_quantiles()`](rm_selected_chart_quantiles.md) |
| Name also occurs in | `.chart_conditioned()`, `.chart_forest()`, `.forest_mixture()` |

## Model and estimand of selected mixture quantiles

Choose component $`d`$ with probability $`p_d`$. Before reporting,
$`Y_d\sim N(\mu_d,\sigma_d^2)`$ with $`\sigma_d^2=\tau_d^2+s^2`$.
Reporting gives weight $`\omega_{dj}`$ on interval $`(b_{j-1},b_j]`$.
Return the generalized inverse of the mixture of individually
normalized distributions.

## Derivation

**Step 1.** Sort signed z cuts and align weight columns in increasing effect
order. Multiply by `cutoff_se` to get `limits`. For positive SD define
$`H_d(x)=\Phi((x-\mu_d)/\sigma_d)`$. Differences of $`H_d`$ give interval
mass, reflecting right tails in `.chart_normal_mass()`.

**Step 2.** Truncate each interval at $`x`$ and sum its weighted mass.

```math
B_d(x)=\sum_j\omega_{dj}\left[H_d(\min(x,b_j))-H_d(\min(x,b_{j-1}))\right].
```

Divide by `norm` $`B_d(\infty)`$. An ordinary component has unit
weights. A supported deterministic component gives $`1\{\mu_d\le x\}`$.

**Step 3.** `C_rm_selected_chart_quantiles` inverts the sum of these CDFs
weighted by `mass`, retaining the atoms. Equal ordinary components
use [`.mixture_intervals()`](dot-mixture_intervals.md). With only atoms, take the first sorted
location reaching the requested cumulative mass, using exact model
`counts` when available.

## What must not change

Weights apply within a component. Never renormalize across posterior
draws. A scalar contour needs a supported publication event.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-prediction.R`
* `tests/testthat/test-plots.R`
