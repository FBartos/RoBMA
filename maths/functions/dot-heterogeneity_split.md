<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Variance of the true effects explained by moderators and random effects

Supplies `summary_R2()` for any prior.

| | |
| --- | --- |
| Function | `.heterogeneity_split()` in [R/summary-R2.R](../../R/summary-R2.R) |
| Refers to | [`.total_division()`](dot-total_division.md) |
| Referred to by | none |
| Name also occurs in | `summary_R2.brma()` |

## Model and estimand of the realized division of the heterogeneity

For a draw of the parameters let $`m_i=x_i^\top\beta`$ be the fitted location of
estimate $`i`$ and $`\sigma_i^2=z_i^\top\Sigma z_i`$ the marginal variance of its random
effects, with their full covariance matrix. Return

```math
M=\frac1n\sum_i(m_i-\bar m)^2,\qquad W=\frac1n\sum_i\sigma_i^2,\qquad T=\sqrt{M+W},\qquad R^2=\frac{M}{M+W}.
```

## Derivation

1. For an estimate drawn at random, the law of total variance gives
   $`\mathrm{Var}(\theta)=\mathrm{Var}_i(m_i)+E_i(\sigma_i^2)`$, where the random
   effects have mean zero.
2. `BayesTools::bt_explained_variance()` gives $`M`$ with the covariances between the
   moderators, and the variance of every moderator on its own.
3. `.prediction_variances()` gives $`\sigma_i^2`$ of each block of random effects. Blocks
   are independent, so that they add up to $`W`$. Slopes of one block are correlated and
   have one row. For clusters split $`\tau_i^2`$ by `rho`.
4. The prior total of [`.total_division()`](dot-total_division.md) differs in three ways. It adds the variances of
   the moderators without their covariances, counts the levels of factors with meandif or
   orthonormal contrasts equally, and counts excluded random effects as included.
   Report both if they differ.

## What must not change

Every estimate has the same weight. A likelihood weight applies to the observed estimate,
not to its true effect. Variances of single moderators do not add up to $`M`$.

## Decisions

* `2026-12-31-heterogeneity-prior-is-the-total`
* `2026-12-31-factor-share-of-r2-priors`

## Checks

`tests/testthat/test-total-heterogeneity.R`
