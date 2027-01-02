<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Bayes factors and posterior probabilities of fitted models

`bf.brma()` and `post_prob.brma()` combine evidence from separate fits.

| | |
| --- | --- |
| Function | `bf.brma()` in [R/comparison.R](../../R/comparison.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.onLoad()` |

## Model and estimand of model evidence ratios

For model $`m`$ with prior $`\pi_m`$, let $`L_m`$ be the full joint
likelihood, including all constants and any observation powers.
Evidence is $`Z_m=\int L_m(y;\theta)\,d\pi_m(\theta)`$ even when the
powered likelihood is unnormalized in $`y`$.
The Bayes factor is $`Z_1/Z_2`$. With prior masses $`p_m`$,
posterior model probabilities are $`p_m Z_m/\sum_j p_j Z_j`$.

## Derivation

1. `.evidence_values()` checks observation identity and retrieves each
   stored bridge or log marginal likelihood.
2. `BayesTools::bf()` receives both results in numerator order and
   the log flag. In logs the ratio is $`\log Z_1-\log Z_2`$. Repeated
   bridges preserve paired differences and the difference of medians.
3. `BayesTools::post_prob()` receives the evidence objects, prior
   weights and names. It normalizes within each repetition, using
   equal prior masses when omitted.

## What must not change

Keep joint evidence separate from estimate or cluster predictive scores.

## Decisions

None recorded

## Checks

* `tests/testthat/test-comparison.R`
