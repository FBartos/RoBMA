<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional posterior of a linear or ordered contrast

Builds the row kernels for [`.ordinate_result()`](dot-ordinate_result.md). The fitted likelihood,
gates and prior components determine the conditional law.

| | |
| --- | --- |
| Function | `.ordinate_plan()` in [R/density-chart.R](../../R/density-chart.R) |
| Refers to | [`.conditional_loglik()`](dot-conditional_loglik.md), [`.merge_ordinate_plans()`](dot-merge_ordinate_plans.md), [`.ordered_joint_tu_plan()`](dot-ordered_joint_tu_plan.md), [`.ordered_joint_uv_zero_plan()`](dot-ordered_joint_uv_zero_plan.md), [`.ordered_joint_wu_zero_eval()`](dot-ordered_joint_wu_zero_eval.md), [`.ordered_share_chart_plan()`](dot-ordered_share_chart_plan.md), [`.ordered_unit_proj()`](dot-ordered_unit_proj.md), [`.ordinate_result()`](dot-ordinate_result.md), [`.posterior_direction()`](dot-posterior_direction.md), [`.robma_ordinate_plan()`](dot-robma_ordinate_plan.md), [`.shared_sd_likelihood()`](dot-shared_sd_likelihood.md), [`.study_scales()`](dot-study_scales.md), [`.total_division()`](dot-total_division.md) |
| Referred to by | [`.coordinate_row_laws()`](dot-coordinate_row_laws.md), [`.merge_ordinate_plans()`](dot-merge_ordinate_plans.md), [`.ordered_2val_endpoint_corners()`](dot-ordered_2val_endpoint_corners.md), [`.ordered_joint_tu_plan()`](dot-ordered_joint_tu_plan.md), [`.ordered_joint_uv_zero_plan()`](dot-ordered_joint_uv_zero_plan.md), [`.ordered_joint_wu_zero_eval()`](dot-ordered_joint_wu_zero_eval.md), [`.ordered_share_chart_plan()`](dot-ordered_share_chart_plan.md), [`.ordered_unit_proj()`](dot-ordered_unit_proj.md), [`.ordinate_result()`](dot-ordinate_result.md), [`.posterior_direction()`](dot-posterior_direction.md), [`.robma_ordinate_plan()`](dot-robma_ordinate_plan.md), [`.scalar_plan()`](dot-scalar_plan.md), [`.shared_sd_likelihood()`](dot-shared_sd_likelihood.md), [`rm_mv_gaussian_normal_eq()`](rm_mv_gaussian_normal_eq.md), [`rm_normal_selection_cond_loglik()`](rm_normal_selection_cond_loglik.md) |
| Name also occurs in | `.ordinate_result()`, `.scalar_plan()` |

## Model and estimand of a contrast ordinate

In one continuous posterior row let $`z`$ contain coefficients and
ordered totals. Condition on the model, prior components, retained
scales, shares and remaining nuisance coordinates. The tested value
is $`X=w^\top z`$. For ordered increments $`T_j P_{jk}`$ with
simplex shares $`P_j`$ and contrast coefficients $`c_j`$, the weight
of total $`T_j`$ is $`S_j=c_j^\top P_j`$. The target is the density
of the contrast in the selected posterior population. On each line
with fixed nuisance state $`H`$ its conditional density is

```math
f(t\mid H,y)=\frac{K(t)}{\int_L^U K(u)\,du},\qquad K(t)=p(y\mid z(t),H)\prod_j p_j(z_j(t)\mid H).
```

The product uses the moving prior laws. Separate rows can instead
condition on a total or integrate over shares as described below.

## Derivation

**Step 1.** `BayesTools::bt_linear_coordinates()` takes the fitted model and
contrast and returns primitive weights, laws, groups and ordered
units. `.ordered_contrast_info()` identifies random shares.
A contrast depending on crossed ordered shares requires KDE or
a test of the total.
[`.ordered_unit_proj()`](dot-ordered_unit_proj.md) supplies their row weights in `W_row`.
Resolve `active` and mixture choices, keeping point coordinates
fixed. With $`m`$ the weights masked by `moving`, set

```math
x=w^\top z,\qquad v=m/(m^\top m),\qquad z(t)=z+v\delta,\qquad \delta=t-x.
```

[`.posterior_direction()`](dot-posterior_direction.md) can replace `direction` $`v`$ while
preserving $`w^\top v=1`$. Holding $`z-vx`$ fixed gives
$`w^\top z(t)=t`$. Dropping a residual coordinate with
$`w_j\ne0`$ gives constant absolute Jacobian $`1/|w_j|`$
by solving for $`z_j`$. It cancels within the row.

**Step 2.** Each nonzero $`v_j`$ maps the prior endpoints $`a_j,b_j`$ to
$`x+(a_j-z_j)/v_j`$ and $`x+(b_j-z_j)/v_j`$. Intersect the
sorted intervals for `left` and `right`. A sole moving term uses
the fixed offset plus its weighted endpoints directly.

**Step 3.** For location, `theta` is the design times the direction including
retained multipliers and every ordered increment rate $`v_j P_{jk}`$.
Add $`\delta\,\mathrm{theta}`$ to location. For log SD, the
analogous `time` multiplies the SD by $`\exp(\delta\,\mathrm{time})`$.
A root SD becomes $`t/w_1`$, rescaling its regression by the new
to old root ratio. Rebuild changed modifiers with
`BayesTools::bt_contributions()` on proposed draws, component scales
with [`.study_scales()`](dot-study_scales.md) and shared axes with [`.shared_sd_likelihood()`](dot-shared_sd_likelihood.md).

**Step 4.** `ordinary_likelihood` uses [`.conditional_loglik()`](dot-conditional_loglik.md) or its cached
Normal implementation. Keep the candidate-dependent selection
normalizer, likelihood powers and any Jeffreys correction. Independent
selection blocks with zero location change cancel. `log_kernel` adds
`BayesTools::bt_log_density()` at each changed primitive or the
centered Normal log density with the sampled ridge SD times its
multiplier. Only factors constant in $`t`$ cancel.

**Step 5.** For Normal location rows write $`r=y-\mathrm{mean\_y}`$ after
cluster and bias terms, $`d=\mathrm{theta}`$ and $`D`$ for
response precision. Independent observations use
$`D_{ii}=h_i/(s_i^2+\tau_{wi}^2)`$. Correlated observations use
$`D=(V+\Sigma_{\rm latent})^{-1}`$ through `.rank_one_solve()`,
block normal equations or Cholesky whitening. With Normal prior
centers $`\mu_j`$ and SDs $`\sigma_j`$, expand the squares
$`(r-d\delta)^\top D(r-d\delta)`$ and
$`(z_j+v_j\delta-\mu_j)^2/\sigma_j^2`$ to obtain

```math
G=d^\top Dr+\sum_j v_j(\mu_j-z_j)/\sigma_j^2,\qquad Q=d^\top Dd+\sum_j v_j^2/\sigma_j^2.
```

Thus $`\log K(t)-\log K(x)=G\delta-Q\delta^2/2`$. Completing
the square gives `gaussian` mean $`M=x+G/Q`$ and SD
$`S=1/\sqrt Q`$ from `gradient` and `precision`. On support,
with standard Normal density and CDF $`\varphi,\Phi`$, the result is

```math
\frac{\varphi((t-M)/S)}{S\{\Phi((U-M)/S)-\Phi((L-M)/S)\}}.
```

**Step 6.** For eligible intercept-only selection rows in qCMDE, retain
$`c_g x+b_g e_g`$ in each group of one context block, where
$`e_g`$ is a standard Normal draw and $`b_g>0`$ its SD multiplier.
Then $`e_g(t)=e_g-\delta c_g/b_g`$. The change is a shear
with unit determinant. Both data density and selection probability
stay fixed. Replace their varying part by

```math
-\tfrac12\sum_g(e_g-\delta c_g/b_g)^2.
```

This adds $`\sum_g e_gc_g/b_g`$ and $`\sum_g(c_g/b_g)^2`$
to prior gradient and precision, or enters `retained_loc` directly.
The latter sum must be positive and at most
$`d^\top V_{\rm sampling}^{-1}d`$. Zero scales keep the ordinary law.

**Step 7.** For fixed scalar offset $`b`$, `BayesTools::bt_exact_sum_prods()`
evaluates the fixed weighted sum. `.exact_offset_residual()` gives
$`y_*=t-b`$. With one unit, or shared shares and
$`c_j=k_j c`$, write $`X=b+WS`$, $`W=\sum_j k_j T_j`$,
$`S=c^\top P`$. For $`S\ne0`$ the inverse on the total chart
is $`W=y_*/S`$ with log Jacobian $`-\log|S|`$. For fixed totals
on one simplex use [`.ordered_share_chart_plan()`](dot-ordered_share_chart_plan.md) with coefficients
$`\sum_j T_j c_j`$. For one unit the four products of the total
endpoints and extreme coefficients bound $`y_*`$. Exterior
single points have zero density. At finite corners with two or three
distinct weights, test the endpoint residual exactly and integrate
the total and shares jointly.

**Step 8.** At $`y_*=0`$, let $`U`$ sum the shares of columns used by any
unit. With unused columns, Dirichlet aggregation gives
$`U\sim\mathrm{Beta}(A,B)`$ with concentrations summed over used
and unused columns respectively. For $`A>1`$, $`E[1/U]`$ exists.
[`.ordered_joint_wu_zero_eval()`](dot-ordered_joint_wu_zero_eval.md) integrates $`U`$ and the total
weighted by the relative shares of used columns. For several units
sharing a simplex with moving totals, the proportional fallback
refuses a share contrast reaching zero outside this regime.

**Step 9.** For a single unit let $`r`$ be the moving total's order from
`.ordered_law_zero_order()`. When $`r>1`$, the inverse absolute
moment exists. For one-signed weights touching zero with $`A=1`$,
evaluate at $`U=0`$. For two distinct
weights $`l<0<h`$, the share on $`h`$ must equal $`-l/(h-l)`$.
In both cases with $`1<r\le 2.5`$, [`.ordered_joint_tu_plan()`](dot-ordered_joint_tu_plan.md)
integrates the total and share jointly. For $`r>2.5`$ vary the
share given the total. For three or more distinct mixed-sign weights
and $`r>1`$, [`.ordered_joint_uv_zero_plan()`](dot-ordered_joint_uv_zero_plan.md) uses the nonzero share
and the positive fraction within it.

**Step 10.** With [`.total_division()`](dot-total_division.md) the prior of moved moderators is that of
`BayesTools::bt_total_budget_plan()`, joint with the SD and the other moderators, in
place of independent primitive laws. The direction leaves $`\tau`$ fixed.
A moved scale slope changes the unit variance and adds `.division_density()`.

**Step 11.** [`.merge_ordinate_plans()`](dot-merge_ordinate_plans.md) and `.merge_plan_list()` restore source
order across states. For IWMDE, `nuisance` may include fixed draws,
retained shares, all but the first column of $`z-vx`$,
bias columns from `.iwmde_bias_nuisance()` and block means of latent
effects. [`.robma_ordinate_plan()`](dot-robma_ordinate_plan.md) passes the sampled coordinate, bounds,
kernel, Normal parameters and proposal predictors to BayesTools.

## What must not change

A proposal predictor must stay fixed when the tested coordinate moves.
Only exact quadratic rows admit the Normal shortcut. Keep offsets,
branch identity and all shared increments together. An inverse
Jacobian acts on the normalized density, never on a structural mass.

## Decisions

None recorded

## Checks

`maths/checks/density-scalar-tests.wl`, `tests/testthat/test-maths-scalar-tests.R`,
`tests/testthat/test-density.R`, `tests/testthat/test-ordered-levels.R`
and `tests/testthat/test-shared-sd-density.R`.
