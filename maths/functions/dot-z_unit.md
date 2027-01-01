<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conducted estimates of one publication unit

Integrates the inverse publication probability of [`.z_conducted()`](dot-z_conducted.md) over the retained variation.

| | |
| --- | --- |
| Function | `.z_unit()` in [R/zplot.R](../../R/zplot.R) |
| Refers to | [`.z_conducted()`](dot-z_conducted.md) |
| Referred to by | [`.z_conducted()`](dot-z_conducted.md) |
| Name also occurs in | `.z_conducted_batch()` |

## Model and estimand of a publication unit

For the unit $`g`$ with $`C=m+Lu`$ and $`u\sim N(0,I_r)`$ the function returns
$`\sum_{i\in g}E_u[h_i(C)/A_g(C)]`$. Here $`h_i`$ is one and the two-sided tail probability of $`Z_i`$ given
$`C`$, or its density on a grid.

## Derivation

1. Without retained variation there is one point. With one dimension the trapezoidal rule converges geometrically.
   It halves the step until the mass and tail change by less than the relative tolerance, and until the
   step in $`C_i`$ is at most 1.5 SDs of $`Z_i`$ given $`C`$, so that the density is smooth, but at most seven
   times (three times in two dimensions). The range covers
   $`\phi(u)/A`$, because $`A`$ is at least the product of the smallest weights.
   Two dimensions use the same rule on a square grid within a circle if all $`Z_i`$ given $`C`$ have an SD of at
   least .5. The radius covers all points at which $`\phi(u)/A`$ exceeds $`e^{-13}`$ of its maximum in eight directions.
2. The other units use at least 128 (products) or 512 points of an additive sequence, and up to 4096 if necessary. $`1/A`$ is large in rare
   contexts without significant estimates. The points therefore have another density with importance weights.
   Under product selection $`A\approx\prod_i\tilde A_i(C_i)`$, where $`\tilde A_i`$ is a step function close to the
   publication probability of one estimate. `.common_factors()` writes $`H=\sum_k\lambda_k\lambda_k'+R`$ with a
   triangular root of $`R`$. It adds up to six factors while $`|R_{ij}|`$ exceeds .05 of the product of the SDs of
   $`Z_i`$ and $`Z_j`$. The factors $`v_k`$ are drawn first and in turn from densities
   proportional to $`\phi(v_k)\prod_iE[1/\tilde A_i(C_i)|v_1,\dots,v_k]`$, with the logarithm of the product interpolated
   between 17 values of $`v_k`$. Then the coordinates of $`R`$ are drawn in turn from densities proportional to
   $`\phi(u_l)/\tilde A_{i(l)}(C_{i(l)})`$. The weight is the product of the inverse factors and normalizing constants.
   It varies little if the estimates are almost independent given the factors, and it corrects any other density.
   For the best result half of the points have the density $`\phi(u-u^*)`$. Here $`u^*`$ is the largest value of
   $`\phi(u)/A`$ on the line to the smallest $`u`$ that moves all $`C_i`$ into the interval with the smallest weight,
   and the weight is $`2\phi(u)/\{\phi(u)+\phi(u-u^*)\}\le 2`$.
   The variance of the mass and tail, and of the mass of step 3, at 64 unrelated points gives the number of points of a draw,
   for a relative error of random points of 20 times the tolerance. The EDR of a draw is a ratio $`T/M`$, so that
   errors of its terms bias also the average over the draws. For the best result
   $`T(1-\mathrm{Var}(M)/M^2)+\mathrm{Cov}(T,M)/M`$ replaces the tail, the correction of second order, with the variance
   and covariance from two halves of the points. Both are reduced if the relative variance exceeds .25, so that the EDR stays
   between zero and one. Without other points, draws whose points agree by chance would stop
   early and bias the average over the draws. Every draw uses another part of the sequence, so that
   most of the errors average out over the draws.
3. If selection conditions on the sampling errors, $`Z_i`$ given $`C`$ can have a small SD $`s_i`$. For the density,
   for the best result, and for the tail of products whose 64 points vary too much (few of them have discoveries), use
   $`E_u[h_i(C)/A(C)]=f_{Z_i}(z)E[1/A(C)|Z_i=z]`$. For products the proposal of step 2 is applied to
   the normal distribution of $`C`$ given $`Z_i=z`$, with two or more points $`z`$ in each interval of
   discoveries with a constant publication weight. For the best result a draw of $`u`$ given $`Z_i=z`$ is
   $`u_0+L_i'(z-m_i-L_iu_0-s_ie_0)/(L_iL_i'+s_i^2)`$ with independent normal $`u_0,e_0`$. Half of the $`u_0`$ are
   shifted by the part of $`u^*`$ orthogonal to $`L_i`$. The mass is then the sum of
   $`P(Z_i\in B)E[1/A(C)|Z_i\in B]`$ for $`B`$ inside and outside of the discovery thresholds, and the tail is the
   second term. The EDR is therefore a proportion.
4. A weight of zero for estimates far below the cutoffs gives $`1/A`$ that grows as $`\exp(\rho u^2/2)`$. Here
   $`\rho`$ is the largest squared distance to a publishable result over the directions $`|d|=1`$ of $`u`$, relative to
   the integrated covariance $`\Sigma`$. For the best result it is
   $`\max_d\min_i(L_id)^2/\Sigma_{ii}`$ with all $`L_id<0`$, or
   $`\min_\lambda|\sum_i\lambda_iL_i/\Sigma_{ii}^{1/2}|^2`$ over averages of the rows. For products it is $`\max_{\mu\ge0}\mu'LL'\mu/\mu'\Sigma\mu`$. The integral is infinite
   above $`\rho=1`$, and extreme contexts determine it shortly before. The limits of the calculation are .9 in
   one dimension and .5, where $`1/A`$ has a finite variance, in more. Products of more than eight estimates use the
   largest eigenvalue, which is an upper bound.

## What must not change

The points of a draw depend on its index and not on the other draws of the batch.

## Decisions

`2026-12-31-zplot-describes-conducted-studies`

## Checks

* `tests/testthat/test-zplot-conducted.R`
