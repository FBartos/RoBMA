<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Source quantiles for a continuous prior curve

Prepares automatic display limits for [`.prior_density_parts()`](dot-prior_density_parts.md).

| | |
| --- | --- |
| Function | `.prior_quantiles_of()` in [R/prior-display.R](../../R/prior-display.R) |
| Refers to | [`.prior_density_parts()`](dot-prior_density_parts.md) |
| Referred to by | none |
| Name also occurs in | `.prior_density_parts()` |

## Model and estimand of the grid quantiles

Not stated for the precise tail levels and treatment of atoms in these
grid guides. The implementation uses the continuous components alone.
For their normalized CDF $`F_c`$, it seeks
$`Q_c(p)=\inf\{x:F_c(x)\ge p\}`$ at
$`p=0.0005,0.25,0.5,0.75,0.9995`$.

## Derivation

1. For one law scale `BayesTools::bt_quantile()` at `probs` and sort.
   The probabilities are symmetric, so reversing order handles a
   negative multiplier.
2. For a mixture evaluate `BayesTools::bt_cdf()` for component $`i`$
   at $`x/a_i`$ on `x_grid`. Complement for negative $`a_i`$.
   Average with weights $`m_i/\sum_j m_j`$ over the smooth components.
3. Between successive CDF values $`c_0,c_1`$ interpolate by
   $`x_0+(p-c_0)(x_1-x_0)/(c_1-c_0)`$. Mark uncovered tails infinite
   and omit the guides if the quartiles cannot be resolved.

## What must not change

The rescaling here is for locating the grid. The plotted curve keeps its mass.

## Decisions

None recorded

## Checks

* `tests/testthat/test-prior-display.R`
* `tests/testthat/test-maths-prior-variance.R`
