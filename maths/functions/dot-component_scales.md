<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Scale multipliers of multivariate random blocks

Used by likelihood, prediction and diagnostic covariance calculations.

| | |
| --- | --- |
| Function | `.component_scales()` in [R/component-scale.R](../../R/component-scale.R) |
| Refers to | [`.explicit_scale_plan()`](dot-explicit_scale_plan.md) |
| Referred to by | [`.evaluate_components()`](dot-evaluate_components.md), [`.explicit_scale_plan()`](dot-explicit_scale_plan.md), [`.mv_kernel()`](dot-mv_kernel.md), [`.scale_plan()`](dot-scale_plan.md), [`.study_scales()`](dot-study_scales.md) |
| Name also occurs in | `.latent_cov()`, `.mv_group_scores()`, `.mv_terms()`, `.ordinate_plan()`, `.prediction_scales()`, `.selection_frame()`, `.study_scales()` |

## Model and estimand of component scale regression

For root $`r`$, let $`t_r\ge0`$ have its SD intercept law, $`\gamma_r`$
the log-SD slopes and $`x_{ir}`$ the nonintercept design for row $`i`$.
The root SD is $`d_{ir}=t_r\exp(x_{ir}^\top\gamma_r)`$.
For block $`b`$ with root $`r(b)`$ and realized variance share $`q_b`$,
the multiplier is $`s_{ib}=\sqrt{q_b}d_{i,r(b)}`$. The row variance
from this block is $`s_{ib}^2\sum_{h:\,\mathrm{owner}(h)=b}a_h K_{h,ii}`$,
using the weights and kernel diagonals in `.prediction_variances()`.

## Derivation

**Step 1.** `.component_scale_plan()` assigns named components or individual
blocks. Untouched nested groups retain a split. Unassigned blocks
in a partially targeted group receive separate intercepts.
Null SDs are zero. A closed gate removes that variance.

**Step 2.** Pass the model, draws and optional prediction frame to
`BayesTools::bt_component_scales()` for `roots`. Independent axes
use the RMS base of [`.explicit_scale_plan()`](dot-explicit_scale_plan.md).

**Step 3.** Select by `block_root` and multiply by the square root of `shares`.
With `newdata = TRUE` average the fitted multipliers within draw
and block before evaluating the pooled design.

**Step 4.** Conditional Gaussian deviations with base kernel $`K_h`$ and
coefficient $`a_h`$ contribute

```math
a_h s_{ib}s_{jb}K_{h,ij}=a_h q_b d_{i,r(b)}d_{j,r(b)}K_{h,ij}.
```

`.component_scale_kernels()` puts the share in the graph coefficient
on the right. R uses the unshared weight with the multipliers on the left.

## What must not change

Apply each variance share once. The SD intercept is on the natural
scale, so zero stays zero. Independent blocks add covariances.

## Decisions

None recorded

## Checks

* `tests/testthat/test-component-scale.R`
* `tests/testthat/test-explicit-sd.R`
