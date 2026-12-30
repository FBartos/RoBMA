<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior projections of independent SD declarations

Supplies explicit random-axis priors to [`.prior_request()`](dot-prior_request.md).

| | |
| --- | --- |
| Function | `.axis_prior()` in [R/prior-allocation.R](../../R/prior-allocation.R) |
| Refers to | [`.independent_share()`](dot-independent_share.md), [`.prior_request()`](dot-prior_request.md) |
| Referred to by | [`.independent_share()`](dot-independent_share.md), [`.prior_request()`](dot-prior_request.md) |
| Name also occurs in | `.prior_request()` |

## Model and estimand of an explicit axis or its common scale

Let Gaussian random coefficients have covariance $`D R D`$ with
independently declared diagonal SDs $`S_j`$. The common scale is
$`A=\sqrt{\sum_j S_j^2/p}`$. A coefficient in basis row $`w`$
has variance $`w^\top D R D w`$. Fitted fractions are ratios of
squared SDs to their sum.

## Derivation

**Step 1.** Keep each declared law with its component probabilities. For an unmixed
row multiply its SD by the absolute basis coefficient. Fixed SDs give
$`A^2`$ and the shares directly.

**Step 2.** For independent half-normal SDs of common scale $`\sigma`$, use
[`.independent_share()`](dot-independent_share.md). Dividing their gamma sum by $`p`$ multiplies
its rate by $`p`$. Thus `shape` is $`p/2`$ and

```math
A^2\sim\operatorname{Gamma}(p/2,p/(2\sigma^2)).
```

Apply the fitted variance multiplier to the beta share and take a
square root for an SD multiplier.

**Step 3.** For two fixed SDs set $`d_j=w_j S_j`$. The projected variance is
$`d_1^2+d_2^2+2d_1d_2 R_{12}`$, an affine law with `intercept` and
`slope`. For two equal-scale half-normal laws use the independent
$`\operatorname{Beta}(1/2,1/2)`$ direction and gamma sum. Multiply
direction nodes by $`\|w\|^2`$ before mixing the sum.

**Step 4.** Use the same share in `.rotated_correlation()` for a shifted pair.
Unmixed correlations retain their direct, exchangeable or LKJ marginal law.

## What must not change

The derived gamma sum and beta fraction require a common half-normal
scale. Their use does not introduce new sampled parameters.

## Decisions

None recorded

## Checks

* `tests/testthat/test-explicit-sd.R`
* `tests/testthat/test-maths-m5.R`
