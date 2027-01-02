<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# One-sided inverse moment of an ordered total

[`.ordered_joint_tu_plan()`](dot-ordered_joint_tu_plan.md) and [`.ordered_joint_uv_zero_plan()`](dot-ordered_joint_uv_zero_plan.md) use these
weights at zero when the inverse total is integrable but variable.

| | |
| --- | --- |
| Function | `.ordered_inv_t_nodes()` in [R/density-ordered-support.R](../../R/density-ordered-support.R) |
| Refers to | [`.ordered_joint_tu_plan()`](dot-ordered_joint_tu_plan.md), [`.ordered_joint_uv_zero_plan()`](dot-ordered_joint_uv_zero_plan.md) |
| Referred to by | [`.ordered_joint_tu_plan()`](dot-ordered_joint_tu_plan.md), [`.ordered_joint_uv_zero_plan()`](dot-ordered_joint_uv_zero_plan.md) |
| Name also occurs in | `.ordered_joint_tu_plan()`, `.ordered_joint_uv_zero_plan()` |

## Model and estimand of the inverse total integral

Let $`T`$ have the continuous active prior density $`f_T`$.
For sign $`s`$ and likelihood factor $`g`$, the required integral
includes the prior mass of the selected side.

```math
I_s=\int_{st>0}g(t)f_T(t)\,dt/|t|.
```

## Derivation

**Step 1.** Set $`x=|t|`$. If $`f_T(sx)\sim C x^{r-1}`$ near zero,
$`x^{r-2}`$ is integrable there exactly when $`r>1`$.
`.ordered_law_zero_order()` uses $`2k+1`$ for a centered order
$`k`$ moment law and the first shape for Gamma and beta laws
starting at zero. Other cases use support and `BayesTools::bt_log_density()`
at zero. Orders infinity and 0.5 serve as upper and lower regime
labels for vanishing and divergent densities in this fallback.
`.ordered_law_zero_regime()` compares the result with one.

**Step 2.** `BayesTools::bt_law_probability()` gives the side probabilities at
the bounds. `BayesTools::bt_quantile()` supplies knots within that
range. Apply `BayesTools::bt_gl_rule()` of order `n_gl` on each
panel with the panel width and density at $`sx`$.

**Step 3.** Near zero for $`1<r\le2.5`$, set $`v=x^{r-1}`$.

```math
\frac{f_T(sx)}{x}\,dx=\frac{f_T(sx)}{(r-1)v}\,dv\ \longrightarrow\ \frac{C}{r-1}\,dv.
```

For retained prior mass $`Z`$, `.ordered_law_zero_log_c()` uses
$`C=\lambda^r/[\Gamma(r)Z]`$ for Gamma rate $`\lambda`$ and
$`C=1/[\mathrm{B}(r,b)Z]`$ for beta second shape $`b`$.
The fallback estimates the coefficient at distance $`10^{-12}`$.

**Step 4.** At a singular finite maximum magnitude $`h`$, use the order
$`q`$ from `BayesTools::bt_law_end_asymp()` on that side.
With $`z=(h-x)^q`$, the absolute multiplier is
$`z^{1/q-1}/(qx)`$. For an infinite tail, $`x=\mathrm{cap}/u`$
gives $`|dx|/x=du/u`$.

**Step 5.** Lowering the first shape by one in the untruncated positive law
gives total weight $`(r+b-1)/(r-1)`$ for beta or
$`\lambda/(r-1)`$ for Gamma. `inv_mass_error` compares these
values to the summed weights where available.

## What must not change

Do not normalize the two signs separately or discard the truncation mass.

## Decisions

None recorded

## Checks

`maths/checks/ordered-density.wl` and `tests/testthat/test-maths-ordered-tests.R`.
