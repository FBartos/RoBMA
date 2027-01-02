<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Publication correction and conditional CDF

Evaluate one step-weighted Gaussian at a time.

| | |
| --- | --- |
| Function | `.selection_parts()` in [R/evaluate.R](../../R/evaluate.R) |
| Refers to | none |
| Referred to by | [`.loo_predictive_normal()`](dot-loo_predictive_normal.md), [`.normal_log_rows()`](dot-normal_log_rows.md), [`.selection_deletion()`](dot-selection_deletion.md) |
| Name also occurs in | `.context_draws()`, `.gaussian_cdf()`, `.gaussian_density()`, `log_lik.brma()` |

## Model and estimand of the reporting adjustment

Let $`Y\sim N(\mu,\sigma^2)`$ before selection. In signed coordinates
$`X=sY`$, $`s=\pm1`$, interval $`I_j`$ has weight $`\omega_j`$
from `draws` or `conditional_weights` given the other reports.
The selected law multiplies the density by $`\omega(X)/Z`$,
$`Z=E[\omega(X)]`$. Return its log multiplier, $`\log Z`$, or
the resulting probability of $`Y\le y`$ for `values`.

## Derivation

**Step 1.** Multiply the descending cutoffs by the original SE to get `lo` and `hi`.
The reflection has unit absolute Jacobian. For clipped intervals compute

```math
A(l,h)=\sum_j\omega_j\{\Phi((h_j-s\mu)/\sigma)-\Phi((l_j-s\mu)/\sigma)\}.
```

**Step 2.** `norm` is $`A`$ on full bins. Subtract survival probabilities in the
right tail. `log_interval` uses $`\log(e^a-e^b)=a+\log(1-e^{b-a})`$
and sums positive weighted masses relative to the largest log term.

**Step 3.** For an observation subtract $`\log Z`$ from the log weight of `region`.
For a CDF intersect each bin with $`X\le y`$ for positive direction
or $`X\ge -y`$ for negative direction and divide the clipped sum by `norm`.

## What must not change

An exempt row has unit multiplier and the ordinary CDF. Recompute the bin
for a new density argument with `.selection_regions()`.

## Decisions

None recorded

## Checks

`tests/testthat/test-selection-predictions.R`
