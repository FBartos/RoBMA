<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Transport of a gated location term

Pass one reversible working regression to a gate update.

| | |
| --- | --- |
| Function | `.location_transport()` in [R/sampler-plan.R](../../R/sampler-plan.R) |
| Refers to | none |
| Referred to by | [`.declare_samplers()`](dot-declare_samplers.md) |
| Name also occurs in | `.declare_samplers()` |

## Model and estimand of transport of a gated location term

Given the other nodes, let $`b\sim N(m,D)`$ be an unbounded slab with a zero
spike. For working response `y`, design `X`, precision $`P`$ and offset
$`o`$, the open predictor is $`o+Xb`$. The target uses the fitted
observation law.

## Derivation

1. Freeze the columns of the fitted design and supply the same offset for both
   gate states. For a mean-centered chart reconstruct the fixed predictor. Apply
   any rotation to both `y` and `X`.
2. In the Gaussian working law, completing the square gives precision
   $`H=D^{-1}+X^\top P X`$ and mean $`H^{-1}(D^{-1}m+X^\top P(y-o))`$. The
   working fields encode powers, variances, blocks or additional innovations.
3. Matching standardized coordinates from the prior to this normal contributes
   $`|H|^{-1/2}|D|^{-1/2}`$ to the open mass. The reverse uses the reciprocal.
   The full graph corrects the working law.

## What must not change

Do not transport multiplied or aliased slopes as direct columns. The centered
latent prior and selection factors stay in the target.

## Decisions

None recorded

## Checks

`tests/testthat/test-bias-model-jumps.R` and
`tests/testthat/test-stage-b-samplers.R`
and `maths/checks/sampler-plan.py`
