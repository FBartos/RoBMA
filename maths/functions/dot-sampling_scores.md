<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Deletion of estimates given sampled errors

Computes the density, tails and moments used by [`.selection_deletion()`](dot-selection_deletion.md) if publication conditions on the sampling errors.

| | |
| --- | --- |
| Function | `.sampling_scores()` in [R/selection-sampling.R](../../R/selection-sampling.R) |
| Refers to | [`.effect_scores()`](dot-effect_scores.md), [`.sampling_deletion()`](dot-sampling_deletion.md), [`.selection_deletion()`](dot-selection_deletion.md) |
| Referred to by | [`.sampling_deletion()`](dot-sampling_deletion.md), [`.selection_cluster_score()`](dot-selection_cluster_score.md), [`.selection_deletion()`](dot-selection_deletion.md), [`log_lik.brma()`](log_lik.brma.md) |
| Name also occurs in | `.selection_deletion()` |

## Model and estimand of sampling-conditioned scores

At fixed parameters write $`Y=m+x+e+u`$ with independent normal sources: effects $`x`$ on which publication is conditioned,
sampling errors $`e\sim N(0,V)`$ and effects $`u\sim N(0,G)`$. Given $`x`$ and $`e`$ the law of $`Y`$ has the publication
weight $`W(Y)/A(x+e)`$, $`A(x+e)=E_uW(m+x+e+u)`$. The target for a deleted set $`D`$ is
$`p(y_D|y_{-D},c)`$, averaged over $`u`$, over $`e_D`$ and over all effects $`x_D`$ of the deleted estimates. The context
$`c`$ has the part of the other effects that is independent of $`x_D`$, and the errors of other estimates as in step 2.

## Derivation

**Step 1.** If no estimates share an effect $`x`$, [`.sampling_deletion()`](dot-sampling_deletion.md) integrates the errors, which include the effects of single estimates.
The other steps are for shared effects. At draws with equal weights, or with $`G=0`$ for the eligible estimates, so that
$`W(Y)=A(x+e)`$, the normal law $`Y\sim N(m,X+V+G)`$ without $`x`$ and $`e`$ gives the score.

**Step 2.** Effects of single estimates belong to their errors: $`V`$ gets their variance on its diagonal. An error that is uncorrelated with the
others, of an estimate that is selected alone, appears in one factor of the likelihood only. `.sampling_law()` averages that factor over it:

```math
L_i(x)=\int N(e;0,V_{ii})\,N(y_i;m_i+x_i+e,G_{ii})\,\frac{w(y_i)}{A_i(x_i+e)}\,de.
```

The errors of other estimates in joint events or with correlated errors keep their sampled values.

**Step 3.** Given $`e_R`$ of the other estimates, $`e_D\sim N(V_{DR}V_{RR}^+e_R,\,V_{DD}-V_{DR}V_{RR}^+V_{RD})`$. `.without_errors()` replaces
the sampled $`e_D`$ by this mean and adds the columns of the Cholesky factor to the loadings of the effects.

**Step 4.** The likelihood is then that of [`.effect_scores()`](dot-effect_scores.md) with $`G`$ as the covariance of an event, and its integrals apply.

## What must not change

All effects of the deleted estimates are averaged, on which publication is conditioned or not. The normalizer depends on the errors, so its
reciprocal is inside the averages.

## Decisions

`2027-01-01-loo-averages-over-effects`

## Checks

* `tests/testthat/test-loo-random-effects.R`
* `tests/testthat/test-cluster.R`
