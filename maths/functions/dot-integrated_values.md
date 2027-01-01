<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# A continuous prior mixed over scales and locations

Provides deterministic display densities and CDFs for projected priors.

| | |
| --- | --- |
| Function | `.integrated_values()` in [R/prior-projection.R](../../R/prior-projection.R) |
| Refers to | [`.beta_product_interval_mass()`](dot-beta_product_interval_mass.md) |
| Referred to by | [`.allocated_sd()`](dot-allocated_sd.md), [`.curve_range()`](dot-curve_range.md), [`.dynamic_prior()`](dot-dynamic_prior.md), [`.project_shrinkage()`](dot-project_shrinkage.md) |
| Name also occurs in | `.curve_range()`, `.prior_pdf()` |

## Model and estimand of a scale mixture

For a continuous base law $`Z`$ independent of $`(C,S)`$, with
$`S>0`$, let $`X=C+SZ`$. The target is its prior law after
integrating the declared mixing variables.

## Derivation

**Step 1.** Use the unit Legendre rule described in [`.beta_product_interval_mass()`](dot-beta_product_interval_mass.md).
For a mixing law with quantile $`Q`$, set $`p=u^2(3-2u)`$.
`BayesTools::bt_quantile()` supplies $`Q(p)`$. Multiply the original
weight by $`dp/du=6u(1-u)`$. A point needs one node of mass one.

**Step 2.** `.cross_nodes()` maps each pair of independent nodes through `fun` and
multiplies their masses. Keep each `centers` entry paired with its
corresponding scale in `nodes`.

**Step 3.** At nodes $`(c_i,s_i)`$ of weights $`w_i`$, invert the affine map
to $`v_i=(x-c_i)/s_i`$. Thus

```math
F_X(x)\approx\sum_i w_i F_Z(v_i),\qquad f_X(x)\approx\sum_i w_i f_Z(v_i)/s_i.
```

Evaluate the base law at these inverses with `BayesTools::bt_cdf()`
or `BayesTools::bt_log_density()`.

## What must not change

Do not interpret quadrature nodes as prior atoms. The density needs the
reciprocal conditional SD even when centers vary.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-prior-variance.R`
* `tests/testthat/test-prior-display.R`
