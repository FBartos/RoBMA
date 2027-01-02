<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Independent and clustered bias models

Declare the switches, continuous parameters and optional study innovations of a
joint proposal.

| | |
| --- | --- |
| Function | `.bias_model_jumps()` in [R/sampler-plan.R](../../R/sampler-plan.R) |
| Refers to | [`.compile()`](dot-compile.md), [`.sampler_sites()`](dot-sampler_sites.md) |
| Referred to by | none |
| Name also occurs in | `.declare_samplers()` |

## Model and estimand of independent and clustered bias models

Given branch `branch` and the inclusion indicators, independent Gaussian rows
use their marginal variances. With scalar study effects the Gaussian mean is
$`m_i+a z_{g(i)}`$ with independent $`z_j\sim N(0,1)`$. Here $`m_i`$
includes the fitted location and any signed PET or PEESE contribution. The
precision includes the integrated within-study variance. A selected row
contributes its observation density times its reporting weight divided by the
reporting probability.

## Derivation

1. [`.sampler_sites()`](dot-sampler_sites.md) supplies gates, the bias label and parameters. Require
   enabled gates, a joint update, the coarse slice policy and no requested
   indicator probabilities. Leave physical random charts and divided totals with
   their existing samplers.
2. With no innovations, `mv$partition` connects rows through sampling covariance
   and every random kernel. `selection$partition` also connects rows selected
   together. Each component of both must be a singleton. The graph supplies all
   powers, row scales and contributions in the fitted predictor basis.
3. Otherwise require precisely the innovations in the scalar `working`
   declaration from [`.compile()`](dot-compile.md). Send the actual `membership`, `obsMean`,
   `prec`, signed cutoffs and weight rows. A nonconstant SD needs a direct site.
   Row scales, weights, exempt observations and general selection graphs keep
   their existing updates.
4. For this automatic proposal require the ordered nine branches, five cutoffs
   and at most 100 cells. Each cell fixes the branch and every indicator. Draw
   the globals and conditionally propose the study vector. `ModeJumps::update()`
   scores the old and new study draws under their respective conditional
   proposals and uses the full fitted graph in the ratio.

## What must not change

Do not infer independence from a diagonal sampling covariance alone. A study
innovation belongs to the conditional proposal exactly once. Cell limits only
choose a sampler.

## Decisions

None recorded

## Checks

`tests/testthat/test-bias-model-jumps.R` and `maths/checks/sampler-plan.py`
