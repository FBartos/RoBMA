<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Choice of coordinate at a zero endpoint

Identifies a share that determines a finite nonzero limit.

| | |
| --- | --- |
| Function | `.select_varying_split()` in [R/density-scalar.R](../../R/density-scalar.R) |
| Refers to | [`.multi_split_zero_density()`](dot-multi_split_zero_density.md), [`.split_zero_asymptotic()`](dot-split_zero_asymptotic.md) |
| Referred to by | [`.ordinate_result()`](dot-ordinate_result.md), [`.scalar_plan()`](dot-scalar_plan.md) |
| Name also occurs in | `.ordinate_result()`, `.scalar_plan()` |

## Model and estimand of the zero endpoint coordinate

For a nonnegative root $`T`$ and independent prior fractions
$`U_j`$, consider $`Y=T^p\prod_j U_j^{p/2}`$, with $`p=1`$
for SD and $`p=2`$ for variance. At zero, seek a conditional
coordinate whose density represents the right limit of the marginal.

## Derivation

1. If a positive variable has density proportional near zero to
   $`x^{a-1}`$, raising it to power $`b>0`$ changes its order
   to $`a/b`$ by the inverse derivative. `BayesTools::bt_zero_order()` and
   [`.split_zero_asymptotic()`](dot-split_zero_asymptotic.md) give the initial orders. Hence compare
   root order $`a_T/p`$ and share orders $`2a_j/p`$.
2. As in [`.multi_split_zero_density()`](dot-multi_split_zero_density.md), a unique order one with
   all others larger gives the finite nonzero product limit.
   For a zero request return that share index when it supplies the
   limit. Otherwise use the moving root (index zero) or the first
   share for a fixed root. Without shares use the root.
3. At a finite upper endpoint reached only when two continuous
   factors are maximal, fixing either below its maximum gives zero
   on every row of that branch even when its marginal left limit is positive.

## What must not change

Conditioning on a strictly positive draw of the sole order-one
factor can give a conditional density of zero on every row.

## Decisions

None recorded

## Checks

`tests/testthat/test-astra-final-fixes.R` and `tests/testthat/test-maths-scalar-tests.R`.
