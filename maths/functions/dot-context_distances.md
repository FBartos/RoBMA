<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Sensitivity to conditioning on reporting context

`.sensitivity()` compares the retained and integrated reporting laws
at fixed posterior draws for each connected block of a selection fit.

| | |
| --- | --- |
| Function | `.context_distances()` in [R/introspection.R](../../R/introspection.R) |
| Refers to | [`.between_share()`](dot-between_share.md) |
| Referred to by | none |
| Name also occurs in | `.context_draws()`, `.grouped_context()` |

## Model and estimand of context reweighting

Let $`C\sim P`$ collect the retained Gaussian sources before selection.
Conditional on $`C=c`$, let $`Z_e(c)`$ be the expectation of the publication
weight under the pre-selection outcome law for event $`e`$. Integrating
context before normalizing tilts its distribution to
$`dQ/dP=W/E_P W`$ with $`W(c)=\prod_e Z_e(c)`$. Report the effective
sample fraction, total variation and interquartile range of $`\log W`$.

## Derivation

**Step 1.** `.context_groups()` joins dependent rows and complete publication
events. `.grouped_context()` and `.context_draws()` pass the model
and draws to `BayesTools::bt_contributions()` and multiply the
resulting coefficients by the transposed design. Redraw retained
sources jointly. On the simple path use shares $`b,h`$ from
[`.between_share()`](dot-between_share.md) and `.within_share()`. A shared $`C_g\sim N(0,1)`$
adds $`\tau_i\sqrt b C_g`$ to the mean, leaving variance
$`se_i^2+h\tau_i^2`$. The shares are $`(\rho,1-\rho)`$ for a
cluster and $`(1,0)`$ for a sole retained multivariate intercept.

**Step 2.** Sum each event log normalizer once without fitting powers. The
conditional reporting law divides by $`W(c)`$, the integrated law
by $`E_P W`$, giving the ratio above. Subtract the maximum, exponentiate
and divide by the sample mean to get `w`. With bars for context averages,

```math
E=\overline W^2/\overline{W^2}=1/\overline{w^2},\qquad T=\tfrac12\overline{|w-1|}.
```

**Step 3.** For Monte Carlo errors, perturb the empirical distribution toward
one draw. Differentiating the first ratio in both moments gives
$`2Ew-E^2 w^2`$ up to an additive constant. For the second, the
normalizer contributes $`-w\overline{w\,\mathrm{sign}(w-1)}/2`$
to $`|w-1|/2`$ up to a constant. `se` divides each sample SD by
$`\sqrt n`$ for $`n`$ contexts. These are first-order approximations
with sign zero at a tie.

**Step 4.** `.sensitivity()` uses evenly spaced posterior rows and type 8 quantiles
at $`0.05,0.5,0.95`$. Report median and maximum simulation errors.
Constant weights give $`E=1,T=0`$ and zero log spread.

**Step 5.** For the largest block median $`T_*`$, `.sensitivity_notify()` warns
at $`T_*\ge 0.10`$ and issues a message for $`0.05<T_*<0.10`$.

## What must not change

Keep the fitted event rule, even for joint selection. Nonselection
draws contribute the constant case. Separate context simulation error
from error in numerically evaluating the event probabilities.

## Decisions

None recorded

## Checks

* `tests/testthat/test-introspection.R`
* `tests/testthat/test-maths-likelihood.R`
