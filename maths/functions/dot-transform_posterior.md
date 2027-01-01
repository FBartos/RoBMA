<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Density in displayed units

Converts a prepared posterior and any prior overlay to the same units.

| | |
| --- | --- |
| Function | `.transform_posterior()` in [R/density-evaluate.R](../../R/density-evaluate.R) |
| Refers to | [`.effect_transform()`](dot-effect_transform.md), [`.posterior_density()`](dot-posterior_density.md) |
| Referred to by | none |
| Name also occurs in | `.line_record()`, `.prepare_plot_impl()` |

## Model and estimand of a transformed density

For an increasing differentiable measure conversion followed by a
link, write $`Y=g(X)`$ for their composition. The displayed law
assigns each interval the original probability of its inverse image.

## Derivation

1. Differentiate $`F_Y(g(x))=F_X(x)`$ on continuous pieces to get
   $`d_Y(g(x))=d_X(x)/g'(x)`$. [`.effect_transform()`](dot-effect_transform.md) supplies
   `value` and `derivative`. Map spikes without changing their masses,
   then recompute the spike height ratio as in [`.posterior_density()`](dot-posterior_density.md).
2. For bounds $`[l,u]`$, `.transform_bounds_pair()` maps endpoints
   by measure then link, taking limits at infinity. Correlation limits
   are $`-1,1`$. `BayesTools::bt_transform_support()` receives
   the endpoint pair and standard link name. Interior quantiles
   transform by $`Q_Y(p)=g(Q_X(p))`$. Map available windows and
   poles, then add poles already given in the target units.

## What must not change

A structural zero has no finite logarithm. Refuse colliding spikes
or unresolved transformed heights. Preserve the fitted test scale.

## Decisions

None recorded

## Checks

`tests/testthat/test-density.R`.
