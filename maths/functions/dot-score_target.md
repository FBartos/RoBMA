<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Deletion units and conditioning for predictive comparisons

`.score()` labels the columns consumed by [`.psis_result()`](dot-psis_result.md) and WAIC.

| | |
| --- | --- |
| Function | `.score_target()` in [R/comparison.R](../../R/comparison.R) |
| Refers to | [`.cluster_terms()`](dot-cluster_terms.md), [`.psis_result()`](dot-psis_result.md) |
| Referred to by | [`.psis_result()`](dot-psis_result.md) |
| Name also occurs in | `.score()`, `log_lik.brma()` |

## Model and estimand of predictive score identity

For parameters $`\theta`$ and retained context $`c`$, a deletion set $`D`$
has log score $`\log p(y_D\mid y_{-D},\theta,c)`$ under the declared
observation law. Normalize each observation law before applying its
power. For powered fits use the log ratio of full to retained likelihoods,
removing each deleted power entirely. This ratio need not integrate to
one over the deleted observations. An estimate is one row, including
both arms of a count pair. A cluster deletion removes all its rows.

For an ordinary Gaussian cluster [`.cluster_terms()`](dot-cluster_terms.md) uses
$`f_i(z)=N(y_i;m_i+b_i z,v_i)`$ with $`b_i=\tau_i\sqrt{\rho}`$,
$`v_i=se_i^2+(1-\rho)\tau_i^2`$ and shared $`Z\sim N(0,1)`$.
Define $`L(A)=E_Z[\prod_{i\in A}f_i(Z)^{w_i}]`$. The cluster
score is $`\log L(g)`$ and an estimate score is
$`\log L(g)-\log L(g\setminus i)`$. Equivalently, average the
powered focal density over the distribution of $`Z`$ updated by
the other rows. Matching the normal exponents gives

```math
f_i(z)^{w_i}=\frac{(2\pi v_i)^{(1-w_i)/2}}{\sqrt{w_i}} N(y_i;m_i+b_i z,v_i/w_i).
```

Keep this constant in the score and use $`v_i`$ for a fresh observation.

## Derivation

1. `.outcome_id()` identifies the ordered observations, sampling
   uncertainties, measure, family and powers. A diagonal matrix and
   the same independent SEs describe the same experiment.
2. Scores use the remaining data. The attribute `sampled` of the scores lists the
   random effects that each of them conditions on, separately for the effects of the deleted
   set and for those of other estimates (`.sampled_sources()`). If there are any, the identity has all
   random terms on which publication is conditioned (`.retained_terms()`) and the
   dependence between estimates (`.publication_context()`), so that only models with the same terms agree. Some branches of a mixture can average while others condition.
   The identity has this fact, but not the draws, which differ between chains.
   `.compared_target()` ignores them for LOO, whose scores at sampled and at
   averaged effects and sampling errors estimate the same quantity. Those of WAIC do not.
   A sampling-conditioned event crossing the boundary also retains
   the other sampling errors. `sampling_events` has these events.
3. Store the partition and column identities. `.comparable_scores()`
   requires matching targets and criteria. `loo::loo_compare()` compares
   aligned pointwise scores by summing paired differences.

## What must not change

An estimate conditional can depend on retained neighbors. Its sum
over rows generally differs from a joint log likelihood.

## Decisions

`2026-10-26-weighted-cluster-loo`, `2027-01-01-loo-averages-over-effects`

## Checks

* `tests/testthat/test-comparison.R`
* `tests/testthat/test-cluster.R`
