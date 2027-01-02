<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Radial precision and effect slopes

Computes radial and Galbraith plot coordinates.

| | |
| --- | --- |
| Function | `.chart_radial()` in [R/plots-radial.R](../../R/plots-radial.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.chart_prepare()` |

## Model and estimand of radial effects

Use the marginal reference $`Y_i\sim N(\mu,s_i^2+\hat t_i^2)`$
with posterior mean row SD $`\hat t_i`$ and adjusted posterior mean
location $`\hat\mu`$. The slope of each point is the observed effect
minus $`c`$, either zero or $`\hat\mu`$.

## Derivation

1. Set `tau` to column means of the marginal SDs. With
   $`x_i=(s_i^2+\hat t_i^2)^{-1/2}`$ plot `z` $`=x_i(y_i-c)`$.
2. The standardized deviation $`z_i-x_i(\hat\mu-c)`$ has unit variance
   under the plug-in reference. Offset the fitted line vertically by
   the two normal critical values. Posterior location quantiles minus
   `shift` give the interval slopes.
3. Intersect the ray $`z=bx`$ with $`x^2+(z/a)^2=r^2`$ for aspect
   $`a`$ and radius $`r`$. This gives $`x=r/\sqrt{1+(b/a)^2}`$.

## What must not change

Use the square of the mean SD here. The band is descriptive for counts,
selection and model averaging. Known sampling covariance can link points.

## Decisions

None recorded

## Checks

* `tests/testthat/test-plots.R`
