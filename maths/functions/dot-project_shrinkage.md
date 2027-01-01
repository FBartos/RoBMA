<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior contrast within a shrinkage unit

Supplies the continuous structured component of [`.linear_prior()`](dot-linear_prior.md).

| | |
| --- | --- |
| Function | `.project_shrinkage()` in [R/prior-projection.R](../../R/prior-projection.R) |
| Refers to | [`.integrated_values()`](dot-integrated_values.md), [`.linear_prior()`](dot-linear_prior.md) |
| Referred to by | [`.linear_prior()`](dot-linear_prior.md) |
| Name also occurs in | `.linear_prior()` |

## Model and estimand of a shrinkage contrast

For a unit of dimension $`d`$ with common random scale $`S`$,
let $`\beta\mid S\sim N_d(0,m^2 S^2 I_d)`$. The target is the
marginal law of $`w^\top\beta`$, with declared multiplier $`m`$.

## Derivation

1. Conditional variance is $`m^2 S^2\sum_j w_j^2`$. Thus `width`
   is $`m\|w\|`$ and the law is a standard normal times `width` and
   the scale. For ridge use the global scale $`G`$. Fixed $`G`$
   gives a normal. With $`G=s\sqrt{\nu/\chi^2_\nu}`$ independent of
   the normal, the ratio gives Student $`t_\nu`$ with scale $`s m\|w\|`$.
2. For group lasso put $`S=G\sqrt L`$, with
   $`L\sim\operatorname{Gamma}((d+1)/2,1/2)`$ in shape-rate form.
   For horseshoe use $`S=G L`$ with standard half-Cauchy $`L`$.
   With slab variance $`V\sim\operatorname{InvGamma}(\nu/2,\nu s^2/2)`$
   the effective SD is $`[1/V+1/(GL)^2]^{-1/2}`$.
3. Cross independent nodes and use [`.integrated_values()`](dot-integrated_values.md). At zero the
   density is $`E[1/S]/(\sqrt{2\pi}m\|w\|)`$. A divergent inverse
   moment gives a pole even if a finite grid misses it.

## What must not change

The dimension is that of the whole unit. A shared scale enters once.

## Decisions

None recorded

## Checks

* `tests/testthat/test-joint-priors.R`
* `tests/testthat/test-prior-display.R`
