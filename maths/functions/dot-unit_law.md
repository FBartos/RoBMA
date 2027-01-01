<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior of a projected random correlation

`.unit_prior()` maps this law for display. `.unit_target()` associates
it with finite draws of the same quantity from [`.unit_correlation()`](dot-unit_correlation.md).

| | |
| --- | --- |
| Function | `.unit_law()` in [R/exchangeable.R](../../R/exchangeable.R) |
| Refers to | [`.unit_correlation()`](dot-unit_correlation.md) |
| Referred to by | [`.block_correlation()`](dot-block_correlation.md) |
| Name also occurs in | `.unit_prior()`, `.unit_target()` |

## Model and estimand of projected correlation probabilities

In a $`p`$-column LKJ vine of shape $`\eta`$ with a leading identity block
of size $`k`$, consider the correlation vector $`r`$ of a scalar with
that block. The targets are a signed projection along a unit vector
and the multiple correlation $`T=\|r\|`$.

## Derivation

1. In vine order write $`r_j=z_j\prod_{h<j}\sqrt{1-z_h^2}`$.
   The independent partial correlations have densities proportional
   to $`(1-z_j^2)^{\eta+(p-j-1)/2-1}`$. The triangular Jacobian
   $`\prod_j(1-z_j^2)^{(k-j)/2}`$ divides the joint density.
   Since $`1-r^\top r=\prod_j(1-z_j^2)`$, the result on the unit ball
   is proportional to $`(1-r^\top r)^{b-1}`$, $`b=\eta+(p-k-1)/2`$.
2. Radial integration gives $`T^2\sim\mathrm{Beta}(k/2,b)`$,
   hence $`f_T(t)=2t^{k-1}(1-t^2)^{b-1}/B(k/2,b)`$ for $`0<t<1`$.
   At zero the right limit is $`2/B(1/2,b)`$ for $`k=1`$ and zero otherwise.
3. By rotation a signed projection has the one-coordinate law
   $`2U-1`$ with $`U\sim\mathrm{Beta}(a,a)`$, $`a=\eta+(p-2)/2`$.
   `.unit_probability()` passes `law`, threshold, slope and shift to
   `BayesTools::bt_law_probability()` for affine density, tails and atom.
   For a square root it passes $`t^2`$ and multiplies only the density
   by $`2t`$, using the limit above. Negative thresholds lie below
   the support of $`T`$ but can lie inside a signed projection's support.
4. Without LKJ use the scalar law with the cell sign. The absolute
   value map accepts only a point, moved to its magnitude, or a uniform
   on $`[-1,1]`$, which becomes uniform on $`[0,1]`$.

## What must not change

Use coefficient dimension `p` for the LKJ law and unit dimension `k`
for the radial Jacobian. Preserve atoms and exclude undefined correlations.
In the original basis reject prior calculations that mix axes or form
a signed contrast from coefficients with incompatible units.

## Decisions

`2026-10-30-centered-factors-are-exchangeable-units`

## Checks

* `tests/testthat/test-exchangeable.R`
* `tests/testthat/test-maths-likelihood.R`
* `maths/checks/shared-factor.wl`
* `maths/checks/projected-correlation.wl`
