<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Coordinates of a sampler declaration

Match each site to its prior and its contribution to the predictor.

| | |
| --- | --- |
| Function | `.sampler_sites()` in [R/sampler-plan.R](../../R/sampler-plan.R) |
| Refers to | none |
| Referred to by | [`.bias_model_jumps()`](dot-bias_model_jumps.md) |
| Name also occurs in | `.declare_samplers()` |

## Model and estimand of coordinates of a sampler declaration

Conditional on the recorded gates and bias label, parameters have the laws in
`model$sites` and `bias_graph`. A declared innovation has an independent
standard normal prior. A signed slope $`b`$ contributes $`b d_i`$, with
`sign` included in $`d_i`$.

## Derivation

1. Read the stored terms, gates and active levels. Use `bt_sampler_scale()` for
   a proposal width when available.
2. For PET set $`d_i=\mathrm{sign}\,s_i`$ and for PEESE use
   $`\mathrm{sign}\,s_i^2`$. Set exempt entries to zero. The intercept
   displacement per unit slope is the row average `shift`.
3. Identify independent normal auxiliaries from `latent$indices`. Leave sampling
   contexts and physical random coefficient charts to their own samplers.

## What must not change

Widths and shifts guide proposals only. The graph supplies the likelihood and
prior probabilities.

## Decisions

None recorded

## Checks

`tests/testthat/test-bias-model-jumps.R`
