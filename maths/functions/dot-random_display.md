<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior masses for random coordinates

Identifies discrete and continuous parts of random-effect plots.

| | |
| --- | --- |
| Function | `.random_display()` in [R/plot-selectors.R](../../R/plot-selectors.R) |
| Refers to | [`.selector_display()`](dot-selector_display.md) |
| Referred to by | [`.plot_values()`](dot-plot_values.md) |
| Name also occurs in | `.block_display()`, `.plot_values()` |

## Model and estimand of random coordinate distributions

For posterior coordinate $`X`$ on defined rows $`D`$ and requested
event $`A`$, the plotted law is $`\Pr(X\in\cdot\mid D,A,y)`$.
A branch fixing $`X=x`$ contributes point mass equal to its conditional
frequency. A continuous branch can yield the same numerical value.

## Derivation

1. Use `.random_quantities()` on the requested basis. Add cluster
   variances by squaring SDs. Match each block to its own root and
   the branch selected in each posterior row, including mixture choices.
2. A root built from separate SDs has point value
   $`\sqrt{\sum_j t_j^2/J}`$ if all are fixed. The scale slopes do not enter,
   because the SDs are at the fitted origin.
   A structural zero survives multiplication by any finite scale.
3. A sum of independent components adds variances. Fixed shares can
   preserve an atom, while a varying split can move a fixed root's
   contribution. Use [`.selector_display()`](dot-selector_display.md) for allocation targets.
   Require positive variance for ratios and correlations where needed.
   A coefficient multiplier remains defined when its block is off,
   but conditional plotting uses block inclusion.
4. Use $`[0,1]`$ for shares and $`[-1,1]`$ or the declared support for
   correlations. A variance multiplier bounded by $`m`$ gives an SD
   multiplier bounded by $`\sqrt m`$.

## What must not change

Determine `atom` from laws and selected paths. Keep `included`
and `defined` separate, even at a point null.

## Decisions

* `2027-01-01-adjusted-heterogeneity-at-the-mean`

## Checks

* `tests/testthat/test-round2-architecture.R`
* `tests/testthat/test-draws.R`
* `tests/testthat/test-component-scale.R`
