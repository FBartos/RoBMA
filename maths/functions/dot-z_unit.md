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
   step in $`C_i`$ is at most 1.5 SDs of $`Z_i`$ given $`C`$, so that the density is smooth.
2. The range covers $`\phi(u)/A`$ up to $`10^{-6}`$, because $`A`$ is at least the product of the
   smallest weights. If the ends still matter, the integral is infinite.
3. More dimensions use a sequence that doubles from 64 to at most 4096 points.
4. If selection conditions on the sampling errors, $`Z_i`$ given $`C`$ can have a small variance. Then
   $`r_i(z)=f_{Z_i}(z)E[1/A(C)|Z_i=z]`$, and the expectation is the ratio of the averages with and without
   $`1/A`$. The SD of the kernel is at least .1.

## What must not change

Use the same points for the numerator and the denominator of a ratio.

## Decisions

`2026-12-31-zplot-describes-conducted-studies`

## Checks

* `tests/testthat/test-zplot-conducted.R`
