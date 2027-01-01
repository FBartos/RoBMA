<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Coefficient SDs, correlations and variance shares

Supplies random formula coordinates for summaries, plot selectors and draws.

| | |
| --- | --- |
| Function | `.random_measures()` in [R/estimates.R](../../R/estimates.R) |
| Refers to | none |
| Referred to by | [`.projected_law()`](dot-projected_law.md), [`.summary_blocks()`](dot-summary_blocks.md), [`summary_heterogeneity.brma()`](summary_heterogeneity.brma.md) |
| Name also occurs in | `.projected_target()`, `.random_quantities()`, `summary_heterogeneity.brma()` |

## Model and estimand of random coefficient summaries

At one posterior row let the fitted random coefficient vector be
$`N(0,t_i^2G)`$ at row scale $`t_i`$. For reported basis $`B`$, the
coefficient covariance is $`t_i^2 BGB^T`$. Report the SDs and correlations
of the contrasts that `BayesTools::bt_random_coefficients()` lists and the
fraction of parent variance assigned to each child.
The common anchor is $`\sqrt{\overline{t_i^2}}`$.

## Derivation

**Step 1.** Pass `plan` and block `draws` to `BayesTools::bt_covariance_at()`
for the unique entries of $`G`$ and relative SDs. Use identity for
standardized coefficients or `BayesTools::bt_basis()` for raw units.
For an incomplete hierarchy expand each $`(x-c)/s=x/s-c/s`$
in each product and retain the coefficients of declared monomials.

**Step 2.** For rows $`l,r`$ of `basis` use symmetry in `.covariance_product()`.

```math
l^T G r=\sum_{i\le j}G_{ij}(l_i r_j+1\{i\ne j\}l_j r_i).
```

`BayesTools::bt_random_values()` uses it for the weights `left` and
`right` of each quantity. Multiply a squared SD by the mean squared
scale over the applicable rows (indicator cell if populated, all
rows otherwise). The SD of a centered factor is missing if its levels
have different SDs in original units.
For a structured block with one correlation parameter, report
that parameter on its defined rows. For example, an AR(1) block
reports the lag-one parameter, even for designs with longer lags.

**Step 3.** For block variance $`v_j`$ use its own mean squared scale or the
common mean square times its share. For each parent recompute
$`v_+=\sum v_j`$ and $`v_j/v_+`$. Within a coefficient allocation
divide squared relative SDs by `variance_multiplier`.

## What must not change

Keep missing correlations and shares at undefined denominators.
Preserve the distinction between coefficient SDs and row projections.

## Decisions

* `2026-10-26-one-predictor-scale-per-summary`
* `2026-10-26-unavailable-original-units-are-missing`
* `2027-01-01-two-modes-of-factor-summaries`

## Checks

* `tests/testthat/test-estimates.R`
* `tests/testthat/test-coefficient-coding.R`
* `tests/testthat/test-round2-architecture.R`
