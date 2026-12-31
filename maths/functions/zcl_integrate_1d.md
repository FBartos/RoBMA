<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The inverse reporting mass and discovery integral

Integrates over the latent context at a fixed study and draw.

| | |
| --- | --- |
| Function | `zcl_integrate_1d()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`zcl_sel_norm()`](zcl_sel_norm.md) |
| Referred to by | [`rm_z_cluster()`](rm_z_cluster.md), [`zcl_integrate_density()`](zcl_integrate_density.md) |
| Name also occurs in | `src/mv_postfit.cpp` |

## Model and estimand of the inverse reporting mass and discovery integral

Let $`U\sim N(0,1)`$, $`m=c+sU`$ and
$`Z\mid U\sim N(m,\sigma^2)`$. For $`A(m)=E[w(Z)\mid U]`$ return
$`E[1/A(m)]`$ and optionally $`E[P(|Z|>t\mid U)/A(m)]`$.

## Derivation

1. `zcl_pdet()` adds disjoint tails to give
   $`D(m)=\Phi((-t-m)/\sigma)+\Phi((m-t)/\sigma)`$.
   At `s` zero divide directly by [`zcl_sel_norm()`](zcl_sel_norm.md).
2. Otherwise integrate $`\phi(u)(1,D(c+su))/A(c+su)`$.
   `zcl_eval_phi_inv_norm()` can subtract log normalizers from
   $`-(u^2+\log(2\pi))/2`$ before exponentiation.
3. For smooth positive weights compare normal quadrature rules with
   9, 15 or 25 nodes. Otherwise divide a finite integration range at
   cuts and threshold crossings. `zcl_gk15_panel()` maps nodes by
   $`u=(a+b)/2+(b-a)x/2`$, multiplying both rules by $`(b-a)/2`$.
   Use the 15-point integral and the absolute difference from the
   embedded 7-point rule to guide subdivision for both outputs.
4. A zero outer-bin weight makes the reciprocal grow like
   $`\exp(s^2u^2/(2\sigma^2)+O(|u|+\log|u|))`$ in that tail by
   normal tail decay. Thus `s` greater than `sigma` implies divergence.
   With zero weights also check endpoint contributions and extend the
   range if needed.

## What must not change

Report failure on unresolved integrals. Rule differences and endpoint
checks give empirical convergence diagnostics.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-regressions.R`
* `tests/testthat/test-maths-native-selection.R`
