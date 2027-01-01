<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Evidence against a continuous point null

Returns the log Bayes factor and both continuous heights in the units
of the comparison.

| | |
| --- | --- |
| Function | `.point_evidence()` in [R/hypothesis.R](../../R/hypothesis.R) |
| Refers to | [`.check_point_null()`](dot-check_point_null.md), [`.ordinate_result()`](dot-ordinate_result.md), [`.project_target()`](dot-project_target.md), [`.scalar_bounds()`](dot-scalar_bounds.md), [`.total_division()`](dot-total_division.md) |
| Referred to by | [`.hypothesis_source()`](dot-hypothesis_source.md), [`.robma_ordinate_plan()`](dot-robma_ordinate_plan.md), [`.scalar_prior()`](dot-scalar_prior.md), [`.scalar_prior_cases()`](dot-scalar_prior_cases.md), [`.several_values()`](dot-several_values.md) |
| Name also occurs in | `.hypothesis_source()` |

## Model and estimand of a point comparison

Under the unrestricted model $`M_1`$ and test event $`E`$, let
$`f`$ and $`f_y`$ be the prior and posterior continuous densities
of $`T`$. The null $`M_0`$ sets $`T=t`$ and takes the nuisance
prior induced by $`M_1`$ given $`T=t,E`$. The requested ratio is
$`BF_{10}=p(y\mid M_1,E)/p(y\mid M_0,E)`$.

## Derivation

**Step 1.** Integrating the likelihood against that conditional prior gives
$`p(y\mid M_0,E)=p(y\mid T=t,M_1,E)`$. Bayes' rule gives

```math
f_y(t)=\frac{p(y\mid M_0,E)}{p(y\mid M_1,E)}f(t),\qquad \log BF_{10}=\log f(t)-\log f_y(t).
```

`.prior_at()` supplies `prior$density` in requested units.
Require a positive finite height and no prior atom at the null.
With [`.total_division()`](dot-total_division.md) a moderator or the remaining SD at zero has no test.
Such a zero can come from the total, from the share or, for a term with several
coefficients, from its direction, and the null does not state which.

**Step 2.** [`.project_target()`](dot-project_target.md) supplies retained draws `z`. For linear targets
use their projected values and `jacobian` one. For a scalar
$`T=w h(X)`$, put $`u=t/w`$. The raw evaluation point
$`x_*`$ and forward absolute derivative $`J`$ are

```math
(x_*,J)=(u,|w|),\quad(\sqrt u,2|w|\sqrt u),\quad(\exp u,|w|/\exp u)
```

for identity, positive variance and log SD respectively.
At zero variance the square map is singular. Use the variance
coordinate itself with `variance_zero` and $`J=|w|`$.
Require continuous draws. [`.check_point_null()`](dot-check_point_null.md) rejects improper
nulls under singular sampling covariance. With a Jeffreys prior on
heterogeneity, the data must still inform it under a scale restriction.
This prior rules out random-effect boundaries except zero correlation
and rank-preserving endpoints of a two-intercept allocation.

**Step 3.** Let $`A`$ denote continuous membership among eligible draws.
The required posterior height is

```math
f_y(t)=P(A\mid E,y)\,f_{X\mid A,E,y}(x_*)/J.
```

For KDE or a Normal approximation, `BayesTools::bt_draws_log_density()`
takes the active sample `x`, raw threshold, method and bounds.
KDE uses [`.scalar_bounds()`](dot-scalar_bounds.md) or `BayesTools::bt_continuous_support()`.
The Normal approximation uses unbounded support. Add `log(mean(active))`.
If the support of a contrast has several parts, use the draws and limits of the part
with the point, times their fraction.

**Step 4.** For qCMDE or IWMDE, [`.ordinate_result()`](dot-ordinate_result.md) passes the evaluation plan,
point, active row IDs, chains and eligible population to
`BayesTools::bt_ordinate()`. This height already includes the
continuous fraction. Divide the resulting height by `jacobian`
once and report the requested threshold and heights in diagnostics.

## What must not change

An atom elsewhere still affects the continuous fraction. Keep the
boundary and precision warnings. A density ratio requires the induced
null nuisance prior even after changing units.

## Decisions

None recorded

## Checks

`tests/testthat/test-density.R`, `tests/testthat/test-jeffreys.R`,
`tests/testthat/test-maths-marginal-means.R`, `tests/testthat/test-maths-marginal-means-jacobian.R`
and `maths/checks/variance-jacobian.wl`
