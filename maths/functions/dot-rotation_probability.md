<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Correlation after moving the intercept

Evaluates prior ordinates and region probabilities for [`.scalar_probability()`](dot-scalar_probability.md)
and `.prior_pdf()`. Posterior density calculations use the same inverses.

| | |
| --- | --- |
| Function | `.rotation_probability()` in [R/scalar-correlations.R](../../R/scalar-correlations.R) |
| Refers to | [`.scalar_probability()`](dot-scalar_probability.md) |
| Referred to by | [`.random_prior()`](dot-random_prior.md), [`.scalar_plan()`](dot-scalar_plan.md), [`.scalar_probability()`](dot-scalar_probability.md) |
| Name also occurs in | `.prior_pdf()`, `.scalar_probability()` |

## Model and estimand of the original intercept and slope correlation

Let Gaussian random coefficients $`(b_0,b_1)`$ have SDs $`(s_0,s_1)`$
and correlation $`r`$. On defined rows the target is
$`Y=\operatorname{Cor}(b_0+c b_1,b_1)`$. The prior has independent
intercept variance share $`U=s_0^2/(s_0^2+s_1^2)`$ and fitted
correlation $`R`$, either direct or twice a beta coordinate minus one.
We need $`P(Y<y)`$, $`P(Y>y)`$ and the continuous density at `at`.

## Derivation

**Step 1.** Positive diagonal scales cancel. Divide the first row of `basis` by its
diagonal entry to obtain `c`. Divide covariance and SD product by
$`s_0s_1`$ and put $`t=c\sqrt{(1-u)/u}`$.

```math
y=\frac{r+t}{\sqrt{1+2rt+t^2}}=\frac{r+t}{\sqrt{1-r^2+(r+t)^2}}.
```

**Step 2.** At fixed $`r`$, keep the sign of $`r+t`$ when solving for `ratio`.

```math
q=\frac{y\sqrt{(1-r^2)/(1-y^2)}-r}{c}>0,\qquad u=(1+q^2)^{-1}.
```

Differentiating gives the factor stored on the log scale by `.rotation_inverse()`.

```math
\left|\frac{du}{dy}\right|=\frac{2qu^2\sqrt{1-r^2}}{|c|(1-y^2)^{3/2}}.
```

For positive `c`, integrate over $`r<y`$ using the upper tail of
$`U`$ for `below`. For negative `c`, include all $`r\le y`$ (`lo`)
and integrate the lower tail over $`r>y`$. For the density integrate
$`f_U(u)|du/dy|`$ over the variable part alone.
At a point mass $`r=y`$ the density needs a one-sided limit.
For positive `c` the inclusive CDF currently includes equality in
the integral, so a pole at $`u=1`$ can give an unresolved product
of zero and infinity.

**Step 3.** For $`|c|<0.05`$ and a nonconstant correlation, fix $`u`$ instead.
Squaring step 1 gives $`r^2+2t(1-y^2)r+t^2(1-y^2)-y^2=0`$.
With `discriminant` $`D=1-t^2(1-y^2)`$, the signed solutions and derivatives are

```math
r_\pm=-t(1-y^2)\pm y\sqrt D,\qquad |dr_\pm/dy|=(ty\pm\sqrt D)^2/\sqrt D.
```

For $`|t|<1`$ use the increasing root alone. For $`|t|>1`$
both roots require $`D>0`$ and equal signs of $`y,t`$.
Add both densities. The CDF contribution is
$`\mathbf{1}_{t<0}+F_R(r_+)-F_R(r_-)`$ with the difference zero
when neither root exists.

**Step 4.** Solving $`D=0`$ and $`|t|=1`$ gives share cuts $`v/(1+v)`$
for $`v=c^2(1-y^2),c^2`$. Use `BayesTools::bt_cdf()` and
`BayesTools::bt_quantile()` on the conditioning law. In each share
interval `width` transform $`p=p_0+w x^2`$, hence $`dp=2wx\,dx`$.
`BayesTools::bt_law_probability()` evaluates the remaining law at its
inverse with the declared slope and shift for a correlation.
`BayesTools::bt_log_density()` supplies the log share density in step 2.

## What must not change

Keep the second root and its absolute Jacobian. A common block scale cancels.
Exclude rows with undefined correlations before computing posterior probabilities.

## Decisions

None recorded

## Checks

* `maths/checks/prior-variance.wl`
* `tests/testthat/test-maths-prior-variance.R`
* `tests/testthat/test-hypothesis-allocations.R`
