<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint Gaussian density from a triangular factor

Base density for [`Event::evaluate()`](rm__sel__Event__evaluate.md) and `Event::logpdf()`.

| | |
| --- | --- |
| Function | `rm::sel::Gaussian::logpdf()` in [src/selection_types.h](../../src/selection_types.h) |
| Refers to | [`rm::sel::Event::evaluate()`](rm__sel__Event__evaluate.md) |
| Referred to by | none |
| Name also occurs in | `src/selection_event.h`, `src/selection_exchange.h`, `src/selection_integrals.cpp`, `src/selection_jags.cpp`, `src/selection_r.cpp`, `src/selection_types.h` |

## Model and estimand of the unselected block density

For $`Y\sim N_n(\mu,V)`$ with positive definite $`V`$, compute

```math
\log f(y)=-\tfrac12[n\log(2\pi)+\log|V|+(y-\mu)^\top V^{-1}(y-\mu)].
```

## Derivation

**Step 1.** Solve $`V=LL^\top`$ by columns within each row. Subtract earlier
products from $`V_{ij}`$. The remainder is $`L_{ij}L_{jj}`$,
so take a square root on the diagonal and divide off it elsewhere.

**Step 2.** `transform` maps independent standard normals to $`Lz`$.
Solve $`Lz=y-\mu`$ forward. The inverse Jacobian is
$`1/\prod_i L_{ii}`$, giving `out`

```math
-n\log(2\pi)/2-\sum_i[\log L_{ii}+z_i^2/2].
```

**Step 3.** `solve` additionally solves $`L^\top b=z`$ backwards to obtain
$`b=V^{-1}(y-\mu)`$ for Gaussian conditioning.

## What must not change

The singular option permits zero pivots for candidate generation. Only a nonsingular factor supports this density or solve.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-selection.R`
* `tests/testthat/test-selection-grouped.R`
