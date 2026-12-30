<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Outcome funnel contours

Constructs model plug-in or posterior predictive bands for [`.chart_funnel()`](dot-chart_funnel.md).

| | |
| --- | --- |
| Function | `.chart_funnel_bands()` in [R/plots-funnel.R](../../R/plots-funnel.R) |
| Refers to | [`.chart_conditioned()`](dot-chart_conditioned.md), [`.chart_funnel()`](dot-chart_funnel.md) |
| Referred to by | [`.chart_funnel()`](dot-chart_funnel.md) |
| Name also occurs in | `.chart_funnel()` |

## Model and estimand of outcome funnel limits

At SE $`s`$ a new observation has preselection location
$`m=\mu+s\beta_{\rm PET}+s^2\beta_{\rm PEESE}`$ with signed slopes
and variance $`s^2+\tau^2`$. The contour gives probabilities
$`0.025,0.5,0.975`$ of the predictive mixture for a common design.
For counts the plug-in law is a descriptive Gaussian approximation.

## Derivation

1. Select the `rows` for posterior prediction. For a plug-in contour
   group all draws by joint model. Replace locations, slopes and
   reporting weights by their group means and each SD by
   $`\sqrt{\sum_{d\in g}t_d^2/n_g}`$. Use `mass` $`n_g/n`$.
2. Set omitted bias terms or heterogeneity to zero. At each `grid`
   value pass the shifted mean and the inner and outer sources to
   [`.chart_conditioned()`](dot-chart_conditioned.md). Product contours describe one observation.

## What must not change

Plug in within occupied models. Preserve posterior frequencies and the
separate roles of variance sources. A dependent best-result group
cannot be replaced by one selected observation.

## Decisions

None recorded

## Checks

* `tests/testthat/test-plots.R`
