<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Evidence for a model event

Supplies inclusion and model probabilities, Bayes factors and their relative simulation error.

| | |
| --- | --- |
| Function | `.inclusion_row()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`.inclusion_scope()`](dot-inclusion_scope.md), [`.total_division()`](dot-total_division.md) |
| Referred to by | [`.inclusion_scope()`](dot-inclusion_scope.md), [`summary.brma()`](summary.brma.md), [`summary_models.RoBMA()`](summary_models.RoBMA.md) |
| Name also occurs in | `summary.brma()`, `summary_models.RoBMA()` |

## Model and estimand of inclusion odds

For the same event $`A`$ let $`\pi=\Pr(A)`$ and $`p=\Pr(A\mid y)`$.
Bayes' rule gives the evidence ratio of $`A`$ to its complement

```math
B_{10}=\frac{p/(1-p)}{\pi/(1-\pi)}.
```

## Derivation

1. Estimate $`p`$ by the fraction of `event` among the draws in `scope`, which are all
   draws by default. With [`.total_division()`](dot-total_division.md) both $`p`$ and $`\pi`$ of a moderator
   are given a positive total ([`.inclusion_scope()`](dot-inclusion_scope.md)), because models without
   heterogeneity have no moderators. Subtract prior log odds from
   posterior log odds. Fixed prior states have no odds comparison.
2. For bounded output with $`n\ge2`$ draws all on one side,
   use one opposite draw for the reporting threshold. At zero this
   gives $`(1-\pi)/[(n-1)\pi]`$ with a less-than sign. At one use
   $`(n-1)(1-\pi)/\pi`$ with a greater-than sign. Keep `p` unchanged.
3. Since $`d\log B_{10}/dp=1/[p(1-p)]`$, the first-order relative
   error in percent is $`100\,\mathrm{MCSE}(p)/[p(1-p)]`$.
   `BayesTools::bt_chain_stats()` receives the chain labels and the influence
   $`1_S[1_A/p-(1-1_A)/(1-p)]`$ of the log odds, whose error is divided by $`P(S)`$
   for scope $`S`$. It is proportional to the indicator if $`S`$ has all draws.
4. For exclusion negate the log ratio, reverse the bound and exchange
   numerator and denominator. Exponentiate only for linear output.

## What must not change

A one-draw reporting bound is a convention, not a confidence limit.
The relative error is undefined at either posterior boundary.

## Decisions

None recorded

## Checks

* `tests/testthat/test-summary.R`
