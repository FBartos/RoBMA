<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Coordinates of retained selection intercepts

Builds the chart and monitor bindings for the selection graph.

| | |
| --- | --- |
| Function | `.selection_coordinates()` in [R/random-graph.R](../../R/random-graph.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.fit_request()` |

## Model and estimand of the retained context

For a retained membership source $`j`$, the selection likelihood
conditions on one innovation $`Z_g\sim N(0,1)`$ per group. With root
SD $`t`$ and kernel weight $`q`$, the monitored intercept deviation is
$`sZ_g`$ where `contextSD` is $`s=t\sqrt q`$. At row $`i`$ the
contribution is $`d_i\sqrt q Z_g`$ for root SD predictor $`d_i`$.

## Derivation

1. `.selection_backend()` chooses a translation $`a`$ of zero or the
   matched location intercept node. A centered chart samples
   `contextB` $`B_g=a+sZ_g`$ with density $`\varphi((B_g-a)/s)/s`$.
2. `charts` passes node, mean and SD for the inverse map
   $`Z_g=(B_g-a)/s`$. The selection law still uses that innovation.
   `contextEffect` multiplies it by $`s`$ for coefficient monitoring.

## What must not change

Only retained sources have coordinates. Require positive SD for an
inverse map and keep the original normalization event.

## Decisions

None recorded

## Checks

* `tests/testthat/test-retained-centering.R`
* `tests/testthat/test-gaussian-joint.R`
