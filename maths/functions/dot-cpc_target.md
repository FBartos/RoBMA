<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Pairwise correlation in an unrestricted random block

Builds the conditional coordinate for posterior density estimation and the marginal law for tests.

| | |
| --- | --- |
| Function | `.cpc_target()` in [R/scalar-correlations.R](../../R/scalar-correlations.R) |
| Refers to | [`.scalar_probability()`](dot-scalar_probability.md) |
| Referred to by | [`.block_correlation()`](dot-block_correlation.md), [`.random_prior()`](dot-random_prior.md), [`.scalar_probability()`](dot-scalar_probability.md), [`.scalar_projection()`](dot-scalar_projection.md), [`.scalar_target()`](dot-scalar_target.md) |
| Name also occurs in | `.block_correlation()`, `.scalar_quantity()` |

## Model and estimand of a pairwise correlation

For centered Gaussian coefficients with covariance $`D R D`$, let
$`D`$ contain their SDs and let $`R`$ have the declared LKJ prior.
On rows where both SDs are positive, the target is
$`R_{ij}=\operatorname{Cov}(b_i,b_j)/(D_{ii}D_{jj})`$ for $`i>j`$.

## Derivation

**Step 1.** Write $`R=LL^\top`$. Given earlier partial correlations, only the last
term of the dot product depends on the selected beta coordinate $`x`$ (`id`).
With remaining row length $`h_i`$ before column $`j`$,

```math
R_{ij}=\sum_{k<j} L_{ik}L_{jk} + h_i(2x-1)L_{jj}.
```

**Step 2.** Pass the block plan and draws with $`x=0,1`$ to `BayesTools::bt_covariance_at()`.
The returned correlations give `lower` and `upper`. Thus the conditional
inverse is $`x=(r-\mathrm{lower})/(\mathrm{upper}-\mathrm{lower})`$
with density factor $`1/(\mathrm{upper}-\mathrm{lower})`$.

**Step 3.** LKJ is invariant to permutation. The marginal of any pair is that of
$`2X_{21}-1`$, with density $`f_{21}((r+1)/2)/2`$.
[`.scalar_probability()`](dot-scalar_probability.md) passes `marginal` (`cpc2x1`), the test point,
scale 2 and offset -1 to `BayesTools::bt_law_probability()`.

## What must not change

Keep the marginal prior distinct from the conditional partial correlation law.
Mixing coefficients requires a new covariance.

## Decisions

None recorded

## Checks

* `tests/testthat/test-hypothesis-allocations.R`
* `tests/testthat/test-density.R`
