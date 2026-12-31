<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional posterior coordinates for a scalar test

Changes one primitive per continuous branch and updates every affected
likelihood term.

| | |
| --- | --- |
| Function | `.scalar_plan()` in [R/density-scalar.R](../../R/density-scalar.R) |
| Refers to | [`.conditional_loglik()`](dot-conditional_loglik.md), [`.law_variance_zero_density()`](dot-law_variance_zero_density.md), [`.ordinate_plan()`](dot-ordinate_plan.md), [`.ordinate_result()`](dot-ordinate_result.md), [`.robma_ordinate_plan()`](dot-robma_ordinate_plan.md), [`.rotation_probability()`](dot-rotation_probability.md), [`.select_varying_split()`](dot-select_varying_split.md), [`.shared_sd_likelihood()`](dot-shared_sd_likelihood.md), [`.split_log_density_combined()`](dot-split_log_density_combined.md), [`.study_scales()`](dot-study_scales.md), [`.total_division()`](dot-total_division.md) |
| Referred to by | [`.ordinate_result()`](dot-ordinate_result.md) |
| Name also occurs in | `.ordinate_result()` |

## Model and estimand of the scalar conditional density

Under the fitted likelihood and prior, condition on the branch and
all retained nuisance draws $`H`$. A component SD is a positive
root times square roots of its variance shares. Other targets include
affine parameters, correlations and SDs at a shifted predictor origin.
For integration coordinate $`X`$, conditional kernel $`K`$ and
inverse $`X=g(Y,H)`$, the reported conditional ordinate is

```math
f_Y(y\mid H)=\frac{K(g(y,H))|\partial g/\partial y|}{\int_L^U K(x)\,dx}.
```

[`.ordinate_result()`](dot-ordinate_result.md) averages over retained rows. Positive variance
tests normally use an SD ordinate. `variance_scale` requests the
variance coordinate itself at zero.

## Derivation

**Step 1.** For primitive $`R`$ with density $`p_R`$, write the raw value
as $`S=b+mR`$ with `shift` $`b`$ and `scale` $`m`$.
Retained square roots of shares multiply the slope alone here,
so a nonzero root offset would miss those factors. A scale
regression multiplies the slope by the exponential shift.
For a conditional correlation interval
use its lower endpoint and width. Map prior endpoints to obtain
`lower` and `upper`. With `candidate` $`x`$ the inverse and prior
factor for the SD or affine coordinate are

```math
R=(x-b)/m,\qquad p_X(x)=p_R(R)/|m|.
```

For $`X=S^2`$ require nonnegative support and use

```math
R=(\sqrt x-b)/m,\qquad p_X(x)=p_R(R)/(2|m|\sqrt x),\quad x>0.
```

`BayesTools::bt_log_density()` takes the branch law and `raw`
inverse. At zero with zero shift use [`.law_variance_zero_density()`](dot-law_variance_zero_density.md).

**Step 2.** If [`.select_varying_split()`](dot-select_varying_split.md) chooses a share, `shift` now stores
the product of the other factors in the requested units. Replace
`x` by `.split_cdf()` of the sampled share. Since
$`dq=f_U(u)\,du`$, the prior log density is zero on the unit
interval. `.split_quantile()` recovers shares at integration nodes.
At the requested point use `p_at` directly in `.replace_share()`
and attach [`.split_log_density_combined()`](dot-split_log_density_combined.md) as log Jacobian.

**Step 3.** If all active branches have fixed intercepts $`B>0`$
and moving log shifts $`X`$,
$`Y=B e^X`$ gives $`g(y)=\log y-\log B`$ and log Jacobian
$`-\log y`$. [`.ordinate_plan()`](dot-ordinate_plan.md) normalizes the shift.
Mixing fixed and moving intercepts sends the fixed rows through
the affine inverse with zero slope, leaving their bounds undefined.

**Step 4.** For a rotated correlation let $`r`$ be fitted correlation,
$`u`$ intercept share and $`t=c\sqrt{(1-u)/u}`$. As in
[`.rotation_probability()`](dot-rotation_probability.md), the displayed value is

```math
y=(r+t)/\sqrt{1+2rt+t^2},\qquad \frac{\partial y}{\partial r}=\frac{1+rt}{(1+2rt+t^2)^{3/2}}.
```

When `.condition_on_share()` holds, restrict support to the sampled
side of $`-1/t`$ if $`|t|>1`$. Normalize each branch separately
and use `.correlation_root()` for its inverse and log derivative.
Otherwise hold $`r`$ fixed and use `.rotation_inverse()` for
the share and its log derivative.

**Step 5.** Update `selected` on the original rows. `.replace_share()` preserves
sibling ratios and group total. `eval_loglik` updates [`.study_scales()`](dot-study_scales.md)
and, for moving modifiers, the predictor from
`BayesTools::bt_contributions()` on those draws. Add
[`.conditional_loglik()`](dot-conditional_loglik.md) or [`.shared_sd_likelihood()`](dot-shared_sd_likelihood.md) to the log
prior factor. [`.robma_ordinate_plan()`](dot-robma_ordinate_plan.md) receives this `kernel`,
support, inverse and, for IWMDE, unchanged prior and bias columns.

**Step 6.** With [`.total_division()`](dot-total_division.md) a moved root SD changes the joint prior of the
moderators and the SD. `BayesTools::bt_total_budget_plan()` moves $`\tau`$
by $`1/m`$ per unit. `.division_plan()` moves the total or the share.
A share or slope that changes the unit variance adds `.division_density()`.

**Step 7.** In original units $`m`$ contains the exponential shift, whose terms differ
between models of the scale. A model with few draws can have most of the
density at a small SD. `.scale_strata()` makes these models strata, so that
`BayesTools::bt_ordinate()` uses draws of each and its error shows how few they are.
A proposal fitted within such a stratum has too few draws and shifts the density,
so that IWMDE averages normalized conditional densities, as qCMDE does.

## What must not change

Keep `display` on the raw target scale. Do not recover a physical
evaluation share by inverting a rounded tail probability. Normalize
in the sampled coordinate and apply the reporting Jacobian once.

## Decisions

None recorded

## Checks

`maths/checks/density-scalar-tests.wl`, `tests/testthat/test-maths-scalar-tests.R`,
`tests/testthat/test-density.R` and `tests/testthat/test-astra-final-fixes.R`.
