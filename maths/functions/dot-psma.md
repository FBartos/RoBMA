<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Default alternative publication-bias mixture

Supplies the alternative mechanisms for model averaging.

| | |
| --- | --- |
| Function | `.psma()` in [R/bias.R](../../R/bias.R) |
| Refers to | [`wf_cumulative()`](wf_cumulative.md) |
| Referred to by | [`.resolve()`](dot-resolve.md) |
| Name also occurs in | `.resolve()` |

## Model and estimand of default bias branch probabilities

Conditional on the alternative, `2w` and `6w` are uniform over two
or six selection models. `PP` is uniform over PET and PEESE. `PSMA`
assigns half to the six selection models together and one quarter to
each regression. All selection branches use [`wf_cumulative()`](wf_cumulative.md).

## Derivation

1. The first two `cuts` are two-sided $`(.05),(.05,.10)`$.
   The other four are one-sided $`(.05),(.025,.05),(.05,.5),(.025,.05,.5)`$.
   Divide `mass` by the number included. `PP` omits these models.
2. For each regression use a half-Cauchy with density
   $`2/[\pi a(1+(\beta/a)^2)]`$ on $`\beta\ge0`$.
   PET uses its configured scale. PEESE multiplies its configured scale
   by $`\sqrt2/\mathrm{unit}`$. Scaling an outcome and its SE by
   $`c>0`$ preserves the PET slope and divides the PEESE slope by
   $`c`$, since its predictor scales by $`c^2`$.

## What must not change

The null mechanism is added separately. Pass the same selection declaration to all generated weight functions.

## Decisions

None recorded

## Checks

* `tests/testthat/test-model-resolution.R`
* `tests/testthat/test-restored-behaviour.R`
