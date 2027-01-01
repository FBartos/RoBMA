<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Marginal posterior density for a point test or a curve

Combines normalized conditional densities across draws and models.

| | |
| --- | --- |
| Function | `.ordinate_result()` in [R/density-evaluate.R](../../R/density-evaluate.R) |
| Refers to | [`.density_diagnostics_row()`](dot-density_diagnostics_row.md), [`.ordered_special_point_groups()`](dot-ordered_special_point_groups.md), [`.ordinate_plan()`](dot-ordinate_plan.md), [`.scalar_plan()`](dot-scalar_plan.md), [`.select_varying_split()`](dot-select_varying_split.md) |
| Referred to by | [`.merge_ordinate_plans()`](dot-merge_ordinate_plans.md), [`.ordered_joint_tu_plan()`](dot-ordered_joint_tu_plan.md), [`.ordered_share_chart_plan()`](dot-ordered_share_chart_plan.md), [`.ordered_special_point_groups()`](dot-ordered_special_point_groups.md), [`.ordinate_plan()`](dot-ordinate_plan.md), [`.point_evidence()`](dot-point_evidence.md), [`.posterior_density()`](dot-posterior_density.md), [`.robma_ordinate_plan()`](dot-robma_ordinate_plan.md), [`.scalar_plan()`](dot-scalar_plan.md) |
| Name also occurs in | `.point_evidence()`, `.posterior_density()` |

## Model and estimand of the continuous posterior ordinate

Let $`E`$ be the requested event, $`C`$ the continuous branch,
$`M`$ the model and $`H`$ its retained nuisance coordinates.
For posterior draws given the data, the continuous part of the law
of $`Y`$ given $`E`$ has density almost everywhere

```math
d(t)=\sum_m \Pr(M=m,C\mid E)\,\mathrm E[f_Y(t\mid H,m,C,E)\mid m,C,E].
```

Its integral is $`\Pr(C\mid E)`$. Structural atoms contribute only
to the discrete part of the law.

## Derivation

**Step 1.** `keep` selects $`E`$. `active` removes atoms within it, giving
`rows` in original order. [`.scalar_plan()`](dot-scalar_plan.md) or [`.ordinate_plan()`](dot-ordinate_plan.md)
supplies the conditional kernel $`K_i`$ on $`[L_i,U_i]`$,
the sampled coordinate $`X_i`$ and, when needed, the inverse
$`x=g_i(t)`$ from the target to that coordinate.

**Step 2.** Write $`Z_i=\int_{L_i}^{U_i} K_i(x)\,dx`$. Changing variables
in the normalized conditional gives the qCMDE contribution.
IWMDE uses a normalized proposal $`q_i`$ on the original support:

```math
D_{Qi}(t)=\frac{K_i(g_i(t))|g_i'(t)|}{Z_i},\qquad D_{Ii}(t)=q_i(X_i)\frac{K_i(g_i(t))|g_i'(t)|}{K_i(X_i)}.
```

For fixed proposal, averaging the latter over $`X_i`$ with law
$`K_i/Z_i`$ cancels the denominator and integrates $`q_i`$
to one. With $`q_i=K_i/Z_i`$, as for parts of a divided total and for small
strata, both methods are equal. Direct rows supply the normalized contribution for either
method. Outside conditional support the contribution is zero.
At a product endpoint the one-sided limit belongs to the marginal
density. Averaging at the endpoint with [`.scalar_plan()`](dot-scalar_plan.md) can miss a
finite contribution from two factors approaching their limits together.

**Step 3.** `BayesTools::bt_ordinate()` receives the plan, `at`, source IDs,
chain labels, method, controls and full selected population with
its activity mask. Selection integration controls go to the
likelihood. With $`N`$ selected rows, $`N_C`$ active rows and
evaluated active subset $`I`$, its estimate is

```math
\widehat d(t)=\frac{N_C}{N}\frac{1}{|I|}\sum_{i\in I}D_i(t).
```

With strata $`g`$ of $`N_g`$ active and $`I_g`$ evaluated rows the average is
$`\sum_g(N_g/N_C)|I_g|^{-1}\sum_{i\in I_g}D_i(t)`$.
The sampled model frequencies already carry posterior model weights.
IWMDE normalization mass is a diagnostic only.

**Step 4.** [`.ordered_special_point_groups()`](dot-ordered_special_point_groups.md) and [`.select_varying_split()`](dot-select_varying_split.md)
separate points needing different coordinates. Restore grid order
after evaluating each group. For two-sided ordered zero limits the
codes $`1,-1,0`$ request paired estimates $`D_+,D_-`$ and
$`P=(D_++D_-)/2`$. For each batch or between-chain variance form,
expanding the two squares gives

```math
V(D_+-D_-)=2V(D_+)+2V(D_-)-4V(P).
```

`se_diff` uses the square root of the larger nonnegative estimate.
Refuse a missing side opposite a positive side, or a gap exceeding
both $`3.5`$ such errors and $`0.02\max(D_+,D_-)`$. Otherwise
report the pooled ordinate and its own precision.

**Step 5.** For a single ungrouped test `.misses_component()` counts evaluated
lines covering `at` in each component against the available count
capped at ten for all-Gaussian plans and one otherwise. A shortfall
triggers all rows for Gaussian plans or no finite terms. Otherwise
flag the estimate. [`.density_diagnostics_row()`](dot-density_diagnostics_row.md) records the result.

## What must not change

Keep the full event denominator, chain membership and zero
contributions. Compare paired limits before pooling. A failed
normalization must remain visible.

## Decisions

None recorded

## Checks

`maths/checks/density-scalar-tests.wl`, `tests/testthat/test-maths-scalar-tests.R`,
`tests/testthat/test-density.R` and `tests/testthat/test-ordered-levels.R`.
