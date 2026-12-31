<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Contours with a retained Gaussian context

Integrates conditional selection for funnel and regression bands.

| | |
| --- | --- |
| Function | `.chart_conditioned()` in [R/plots-funnel.R](../../R/plots-funnel.R) |
| Refers to | [`.chart_quantile()`](dot-chart_quantile.md) |
| Referred to by | [`.chart_funnel_bands()`](dot-chart_funnel_bands.md), [`.chart_regplot()`](dot-chart_regplot.md) |
| Name also occurs in | `.chart_funnel_bands()`, `.chart_regplot()` |

## Model and estimand of conditional reporting

At each draw let $`H\sim N(0,1)`$ and
$`Y\mid H=h\sim N(\mu+c h,t^2+s^2)`$ before publication.
The target integrates the normalized reported CDF over $`H`$ before
inversion. The context SD $`c`$ combines sources outside the reporting law.

## Derivation

**Step 1.** `.funnel_sources()` adds variances by declared role. A retained
sampling error moves $`s^2`$ into `context` squared while `cutoff_se`
stays fixed. For a deterministic response the occupied weight
cancels if positive almost surely over the context. The code rejects
any zero bin weight even when a fixed context cannot reach that bin.

**Step 2.** For ordinary rows convolve the context directly, giving `total`
$`\sqrt{t^2+c^2}`$. For selected rows approximate

```math
\int F^*(x\mid h)\phi(h)\,dh\ \simeq\ \sum_l p_l F^*(x\mid h_l).
```

Each `probability` is the exponentiated log quadrature weight
times $`\phi(h_l)`$. Form `centers` $`\mu+c h_l`$ and multiply
`mass` by these probabilities.

**Step 3.** Pass ordinary and expanded rows together to [`.chart_quantile()`](dot-chart_quantile.md).
Check successive quantiles under finer rules.

## What must not change

Keep the normalizer inside the context integral. Equal total variances
alone do not establish equal reporting laws.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-prediction.R`
* `tests/testthat/test-plots.R`
