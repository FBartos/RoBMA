<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integration with respect to the total prior

The joint ordered plans use this rule to normalize their row densities.

| | |
| --- | --- |
| Function | `.ordered_prior_t_nodes()` in [R/density-ordered-support.R](../../R/density-ordered-support.R) |
| Refers to | none |
| Referred to by | [`.ordered_joint_tu_plan()`](dot-ordered_joint_tu_plan.md), [`.ordered_joint_uv_zero_plan()`](dot-ordered_joint_uv_zero_plan.md), [`.ordered_joint_wu_zero_eval()`](dot-ordered_joint_wu_zero_eval.md) |
| Name also occurs in | `.ordered_joint_tu_plan()`, `.ordered_joint_uv_zero_plan()`, `.ordered_joint_wu_zero_eval()` |

## Model and estimand of the total prior integral

For the active continuous prior $`T\sim f_T`$, the target is
$`\mathrm{E}[g(T)]=\int g(t)f_T(t)\,dt`$ over its full support.
Typically $`g`$ is the likelihood integrated over the allocation.

## Derivation

**Step 1.** Split the support at `BayesTools::bt_quantile()` values of `law`,
the finite midpoint and `extra` knots. For unit nodes and weights
from `BayesTools::bt_gl_rule(n_gl)`, set $`t=a+(b-a)x`$
on an ordinary panel. Multiply the weight by $`(b-a)f_T(t)`$
using `BayesTools::bt_log_density()` at the nodes.

**Step 2.** For a finite end $`e`$, `BayesTools::bt_law_end_asymp()` supplies
the order and coefficient on that side. When the order $`q<1`$,
write $`z=|t-e|^q`$. If $`f_T(t)\sim C|t-e|^{q-1}`$, then

```math
f_T(t)|dt/dz|=f_T(t)z^{1/q-1}/q\longrightarrow C/q.
```

Use this limit for `small` distances and scale by the panel width in
$`z`$. Either infinite tail uses $`t=c\pm h(1-x)/x`$, with
density multiplier $`h/x^2`$ beyond the corresponding cap.

## What must not change

Keep the weights unscaled so the caller can check their sum against one.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-ordered-tests.R`.
