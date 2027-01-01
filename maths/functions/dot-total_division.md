<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Division of the total heterogeneity by `prior_R2()`

Binds `prior_heterogeneity` and `prior_mods = prior_R2()` to the design and the random effects.

| | |
| --- | --- |
| Function | `.total_division()` in [R/request.R](../../R/request.R) |
| Refers to | [`.unit_variance()`](dot-unit_variance.md) |
| Referred to by | [`.divided_part()`](dot-divided_part.md), [`.division_target()`](dot-division_target.md), [`.heterogeneity_split()`](dot-heterogeneity_split.md), [`.inclusion_row()`](dot-inclusion_row.md), [`.linear_prior()`](dot-linear_prior.md), [`.ordinate_plan()`](dot-ordinate_plan.md), [`.point_evidence()`](dot-point_evidence.md), [`.scalar_plan()`](dot-scalar_plan.md), [`.scalar_target()`](dot-scalar_target.md), [`.scale_target()`](dot-scale_target.md), [`.share_loglik()`](dot-share_loglik.md) |
| Name also occurs in | `.resolve()` |

## Model and estimand of the divided total heterogeneity

Let $`\beta`$ be the slopes of the moderators, centered over the estimates, and
$`c(\psi)\tau^2`$ the mean marginal variance of the random effects over the
estimates, all of them included. The total heterogeneity is

```math
T^2=\sum_j\mathrm{Var}_i(x_{ij}^\top\beta_j)+c(\psi)\tau^2.
```

$`T`$ has the prior `prior_heterogeneity`, and `prior_R2()` is the prior of the share
of the first part and of its division between the moderators
(`BayesTools::bt_total_budget()`). Estimates have equal weights. By default the
random effects absorb the variance of an excluded moderator. If it leaves the model instead
(`gate_action = "remove"`), $`\tau`$ and the included moderators keep their priors, and
$`T`$ is the total before this exclusion, which is larger than the one in the model. Zero total
heterogeneity leaves neither moderators nor random effects.

## Derivation

1. $`T`$, the share, its division and the directions of the slopes are independent.
   They give $`\beta`$ and then $`\tau=\sqrt{(T^2-\sum_jV_j)/c(\psi)}`$. Under
   removal the sum contains the excluded moderators as well.
2. The null of $`T`$ is a point at zero. `total_inclusion` is the prior probability
   of a positive total, `weight` of the alternative divided by the sum of both weights.
3. [`.unit_variance()`](dot-unit_variance.md) gives $`c(\psi)`$, which is one with one SD for all estimates.
4. $`\mathrm{Var}_i`$ counts the levels of factors with meandif or orthonormal contrasts
   equally, as in a balanced design (`BayesTools::bt_r2_budget()`), so that their prior does not depend on
   the number of estimates per level.
5. The columns of a factor without an intercept contain the mean of the estimates, whose
   variance over them is zero. The division has no prior for it and refuses this coding.

## What must not change

The prior of the total does not depend on the moderators in the model, except under removal. Likelihood weights do not weight
the variance over the estimates.

## Decisions

`2026-12-31-heterogeneity-prior-is-the-total`

## Checks

`tests/testthat/test-total-heterogeneity.R`
