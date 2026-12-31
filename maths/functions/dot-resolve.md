<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Analysis model and default priors

Resolves the priors and sampling model on the rows retained for analysis.

| | |
| --- | --- |
| Function | `.resolve()` in [R/request.R](../../R/request.R) |
| Refers to | [`.attach_variance()`](dot-attach_variance.md), [`.bias_plan()`](dot-bias_plan.md), [`.bind_allocation_gates()`](dot-bind_allocation_gates.md), [`.component_switches()`](dot-component_switches.md), [`.explicit_scale_plan()`](dot-explicit_scale_plan.md), [`.mv_plan()`](dot-mv_plan.md), [`.psma()`](dot-psma.md), [`.scalar_mixture()`](dot-scalar_mixture.md), [`.scale_plan()`](dot-scale_plan.md), [`.selection_plan()`](dot-selection_plan.md), [`.unit_sd()`](dot-unit_sd.md) |
| Referred to by | [`.fit_request()`](dot-fit_request.md), [`.zero_order()`](dot-zero_order.md) |
| Name also occurs in | `.fit_request()` |

## Model and estimand of the resolved prior specification

For retained rows the unadjusted location is $`\mu_i=x_i^\top\beta`$.
Before selection, normal estimates have law $`N(X\beta,V+T)`$
without bias terms. Sampling errors and random effects are independent
with covariances $`V,T`$. For paired counts the location is a log odds or log rate
contrast. The target is the joint prior specification on the fitted
design, including SD intercepts, term inclusion and bias branches.

## Derivation

**Step 1.** `.training_frame()` fixes `use` for outcome, design, both axes of
`V` and auxiliary columns. `.fixed_design()` determines coefficient
units. With default options, `unit` $`U`$ from [`.unit_sd()`](dot-unit_sd.md) and
`multiplier` $`c`$, the ordinary continuous defaults are

```math
\beta_0\sim N(0,(cU/2)^2),\quad \beta_j\sim N(0,(cU/4)^2),\quad t\sim N^+(0,(cU/4)^2),\quad b_j\sim N(0,(c/2)^2).
```

Here $`t`$ is the heterogeneity SD, $`b_j`$ a log-SD slope
from [`.scale_plan()`](dot-scale_plan.md) and $`N^+`$ doubles the positive normal density.
`default` reads the corresponding fractions from `RoBMA.get_option()`.

**Step 2.** For medicine, pass the subfield (default Cochrane), parameter
and measure to `BayesTools::prior_informed()`. The lookup also accepts
van Erp and Oosterwijk, which substitute a psychology SMD law
for both requested parameters. Medical subgroups use the calibrated
centered Student law for effects and inverse gamma for SDs
(half-normal for risk differences). Moderator scales use half
the effect scale by default. For several centered contrasts
of one term, with adjusted Student scale $`s`$ and degrees
of freedom $`\nu`$, pass a shared inverse-chi scale to
`BayesTools::prior_regularized()` for ridge coefficients.

```math
A=cs\sqrt{\nu/Q},\quad Q\sim\chi^2_\nu,\quad \beta_{\rm term}\mid A\sim N(0,A^2 I).
```

This gives Student marginals and a rotation-invariant joint law.

**Step 3.** `choose` resolves explicit priors before defaults. [`.scalar_mixture()`](dot-scalar_mixture.md)
handles lists and `.split_spike()` separates a single-model gate.
Averaging uses separate null laws, ordinarily points at zero.
Disabling the alternative leaves its null in every model.

**Step 4.** [`.mv_plan()`](dot-mv_plan.md) fixes random-effect ownership. A shared coefficient
supplies one prior. Explicit random SD priors keep their units.
Use [`.attach_variance()`](dot-attach_variance.md) for a common scale, [`.explicit_scale_plan()`](dot-explicit_scale_plan.md)
for complete separate declarations and `.component_scale_plan()`
for named scale predictors. [`.component_switches()`](dot-component_switches.md) and [`.bind_allocation_gates()`](dot-bind_allocation_gates.md)
apply exclusions after allocation.

**Step 5.** The PET and PEESE offsets use $`\mathrm{se}_i`$ and
$`\mathrm{se}_i^2`$. A change of outcome units cancels in
the PET slope and inverts in the PEESE slope. Relative to SMD,
the default positive Cauchy scales are one and $`5\sqrt{2}/U`$.
[`.psma()`](dot-psma.md) supplies ensemble alternatives and [`.bias_plan()`](dot-bias_plan.md)
normalizes their masses with the null. [`.selection_plan()`](dot-selection_plan.md)
assigns the sources retained during selection.

## What must not change

Rescale a prior once. The general multiplier does not change bias
mechanisms, point masses or SDs declared in `prior_random()`.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-declared-priors.R` and `tests/testthat/test-model-resolution.R`.
