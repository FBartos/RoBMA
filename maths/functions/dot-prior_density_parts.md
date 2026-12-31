<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior curve and point probabilities

Prepares the numerical layers of a scalar prior panel or overlay.

| | |
| --- | --- |
| Function | `.prior_density_parts()` in [R/prior-display.R](../../R/prior-display.R) |
| Refers to | [`.curve_range()`](dot-curve_range.md), [`.effect_transform()`](dot-effect_transform.md), [`.point_masses()`](dot-point_masses.md) |
| Referred to by | [`.curve_range()`](dot-curve_range.md), [`.mapped_density()`](dot-mapped_density.md), [`.plot_prior_overlay()`](dot-plot_prior_overlay.md), [`.prior_panel()`](dot-prior_panel.md), [`.prior_poles_of()`](dot-prior_poles_of.md), [`.prior_quantiles_of()`](dot-prior_quantiles_of.md) |
| Name also occurs in | `.omega_prior()`, `.prior_panel()` |

## Model and estimand of a displayed prior density

Let $`X_i`$ have component probability $`m_i`$ and multiplier
$`a_i`$. The source variable is $`a_i X_i`$ in branch $`i`$.
For an increasing reporting map $`g`$, display the continuous density
of $`Y=g(a_i X_i)`$ and each atom's probability separately.

## Derivation

**Step 1.** For a point at $`x_i`$ move its mass to $`g(a_i x_i)`$.
[`.point_masses()`](dot-point_masses.md) combines equal locations before transformation.

**Step 2.** On the source grid `x`, component $`i`$ has inverse $`x/a_i`$.
For the continuous set $`C`$, interval probabilities give

```math
f_Y(g(x))=\frac{1}{g'(x)}\sum_{i\in C}\frac{m_i}{|a_i|}f_i(x/a_i).
```

Accumulate `y` with `.prior_pdf()`. Divide by `jacobian` using
$`1,e^x,1-\tanh^2 x`$ for identity, exponential or hyperbolic
tangent, or the derivative from [`.effect_transform()`](dot-effect_transform.md).

**Step 3.** A supplied `window` starts with equally spaced source points and can
miss gaps. Automatic grids use [`.curve_range()`](dot-curve_range.md) and add support and
gap points as space permits. Both omit flagged singular endpoints
and missing densities. Only automatic grids retry unavailable linear
evaluations pointwise and drop infinite densities when at least two
finite points remain. Map bounds, poles and available quantile guides
to display units.

## What must not change

The continuous integral is $`\sum_{i\in C}m_i`$ over full support.
Neither a display window nor a coordinate change renormalizes it.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-prior-variance.R`
* `tests/testthat/test-maths-prior-variance-identities.R`
* `tests/testthat/test-prior-display.R`
