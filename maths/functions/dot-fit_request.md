<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior population of the resolved analysis

Bind sampling controls to the fitted probability model.

| | |
| --- | --- |
| Function | `.fit_request()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.compile()`](dot-compile.md), [`.new_analysis()`](dot-new_analysis.md), [`.resolve()`](dot-resolve.md) |
| Referred to by | [`update.brma()`](update.brma.md) |
| Name also occurs in | `BMA()`, `BMA.glmm()`, `BMA.mv()`, `BMA.norm()`, `RoBMA()`, `RoBMA.mv()`, `bPEESE()`, `bPEESE.mv()`, `bPET()`, `bPET.mv()`, `brma()`, `brma.glmm()`, `brma.mv()`, `brma.norm()`, `bselmodel()`, `bselmodel.mv()` |

## Model and estimand of the fitted posterior draws

For model state $`j`$, parameters and retained effects $`t`$, sample
from $`p(j,t\mid y)\propto p(j)p(t\mid j)L_j(y\mid t)`$
given the retained rows, fitted designs, known sampling errors, case powers
and resolved priors.

## Derivation

1. [`.resolve()`](dot-resolve.md) fixes those inputs. [`.compile()`](dot-compile.md) combines the likelihood
   and priors. Keep all monitored coordinates aligned with this model.
2. Supply `model`, initial values where specified, modules and chain controls
   to `BayesTools::bt_fit()` or to `BayesTools::bt_autofit()` with the
   assessment rule. [`.new_analysis()`](dot-new_analysis.md) records the resulting joint population.

## What must not change

Data-only and prior-only requests produce no posterior draws.

## Decisions

None recorded

## Checks

`tests/testthat/test-cluster.R`
