<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior curves and structural spikes

Prepares the posterior law separately for each requested level.

| | |
| --- | --- |
| Function | `.posterior_density()` in [R/density-evaluate.R](../../R/density-evaluate.R) |
| Refers to | [`.ordinate_result()`](dot-ordinate_result.md), [`.point_masses()`](dot-point_masses.md), [`.project_target()`](dot-project_target.md), [`.scalar_bounds()`](dot-scalar_bounds.md) |
| Referred to by | [`.transform_posterior()`](dot-transform_posterior.md) |
| Name also occurs in | `.prepare_plot_impl()` |

## Model and estimand of the plotted posterior law

Within the event returned by [`.project_target()`](dot-project_target.md), the law of the
reported quantity is $`d(t)\,dt+\sum_j p_j\delta_{a_j}(dt)`$.
Here $`d`$ integrates to the continuous probability, and $`p_j`$
is the probability of structural value $`a_j`$.

## Derivation

**Step 1.** Keep rows where the quantity is defined. Apply requested inclusion
to the final nonzero contrast unless `.averages_spikes()` applies.
A single model with spike-and-slab priors averages over the spike
under either setting. Any reduction in retained rows also sets the
curve's `conditional` flag. [`.point_masses()`](dot-point_masses.md) counts atoms
at each distinct value. Divide by the total retained count,
including continuous rows. A purely atomic law has no curve.

**Step 2.** For continuous draws with median $`m`$ and SD $`s`$, extend
their range by $`s`$ on both sides and intersect with the bounds
from [`.scalar_bounds()`](dot-scalar_bounds.md) or `BayesTools::bt_continuous_support()`
for the model, weights and event. Sample uniformly in the resulting
interval or uniformly in $`u=\operatorname{asinh}((x-m)/s)`$
and invert by $`x=m+s\sinh u`$. This selects evaluation sites.

**Step 3.** [`.ordinate_result()`](dot-ordinate_result.md) evaluates the continuous density there.
Omit nonpositive SD sites before log or square transforms, and
omit zero for a linear prior pole identified by
`BayesTools::bt_linear_probability()`. With a divided total heterogeneity also omit
zero and one if the prior density there is infinite or unknown. For $`x>0`$,

```math
d_{\log X}(\log x)=x d_X(x),\qquad d_{X^2}(x^2)=d_X(x)/(2x).
```

These follow by dividing by the forward derivative. Map bounds
and spike locations by the same function.

**Step 4.** For a mixed display, `ratio` equals the largest curve height
divided by the largest mass. Each spike height is `ratio` times
its probability. With only one kind of measure the ratio is one.

## What must not change

The grid window does not truncate or renormalize the law. Keep
structural probability separate from the height used for drawing.

## Decisions

None recorded

## Checks

`tests/testthat/test-density.R` and `tests/testthat/test-marginal-method.R`.
