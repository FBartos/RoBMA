<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Independent bias models

Declare the switches and continuous parameters for a joint proposal.

| | |
| --- | --- |
| Function | `.bias_model_jumps()` in [R/sampler-plan.R](../../R/sampler-plan.R) |
| Refers to | [`.sampler_sites()`](dot-sampler_sites.md) |
| Referred to by | none |
| Name also occurs in | `.declare_samplers()` |

## Model and estimand of independent bias models

Given the observed rows, the target in branch `branch` and gate state $`g`$ is
the joint prior times the product of the fitted row densities, including
publication normalization and any likelihood powers. Each integrated Gaussian
effect contributes its variance to its row.

## Derivation

1. [`.sampler_sites()`](dot-sampler_sites.md) supplies gates, the bias label and parameters. Require
   enabled gates, a joint update, the coarse slice policy and no requested
   indicator probabilities.
2. Reject a sampled random backend or innovation. A divided total has
   dependent parameters even for constant loadings. Keep its own updates.
3. `mv$partition` connects rows through sampling covariance and every random
   kernel. `selection$partition` also connects rows selected together. Each
   component of both must be a singleton.
4. Send all sites to `BayesTools::bt_sampler_program()`. A centered design, a
   slope multiplier or a row scale changes the graph density evaluated at both
   endpoints. No fixed design or common variance enters this declaration. The
   native sampler also checks closure of the graph.

## What must not change

Diagonal sampling errors alone do not establish independence. A proposal
approximation must never replace a fitted density.

## Decisions

None recorded

## Checks

`tests/testthat/test-bias-model-jumps.R`
