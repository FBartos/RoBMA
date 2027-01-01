<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The rotated Gaussian likelihood

Scores blocks from [`.eig2_graph()`](dot-eig2_graph.md) and [`.eig2_fixed_graph()`](dot-eig2_fixed_graph.md) in the sampling eigenbasis.

| | |
| --- | --- |
| Function | `MvEig2::logDensity()` in [src/selection_jags.cpp](../../src/selection_jags.cpp) |
| Refers to | [`.eig2_fixed_graph()`](dot-eig2_fixed_graph.md), [`.eig2_graph()`](dot-eig2_graph.md) |
| Referred to by | none |
| Name also occurs in | `src/mv_postfit.cpp`, `src/selection_jags.cpp` |

## Model and estimand of the rotated Gaussian likelihood

For $`m`$ observations with mean `mean` and covariance
$`M=V+aI+b\mathbf1\mathbf1^\top`$, `drmmv_eig2` returns the joint log
density conditional on the two variance components and the mean.

## Derivation

**Step 1.** Rotate the residual by $`Q^\top`$ where $`V=Q\operatorname{diag}(\lambda)Q^\top`$.
This has absolute Jacobian one. With `z` the rotated residual,
$`u=Q^\top\mathbf1`$ and $`D=\operatorname{diag}(\lambda_i+a)`$,
its covariance is $`D+buu^\top`$. Diagonal `V` needs no rotation.

**Step 2.** The determinant lemma gives `denom` $`d=1+b u^\top D^{-1}u`$
and `logdet` $`=\sum_i\log D_{ii}+\log d`$.

**Step 3.** The inverse rank-one update gives the quadratic below. Expanding
the square proves equality for $`c=u^\top D^{-1}z/d`$ when $`b>0`$.

```math
z^\top D^{-1}z-b(u^\top D^{-1}z)^2/d=b c^2+\sum_i (z_i-bcu_i)^2/D_{ii}.
```

**Step 4.** Return $`-(m\log(2\pi)+\mathrm{logdet}+\mathrm{quad})/2`$.

## What must not change

At $`b=0`$ the node sets $`c=0`$ since only $`bc`$ and $`bc^2`$
matter. [`.eig2_fixed_graph()`](dot-eig2_fixed_graph.md) supplies zero `u` with $`a=b=0`$.
Keep the positive diagonal requirement.

## Decisions

None recorded

## Checks

* `tests/testthat/test-mv-fastpaths.R`
* `maths/checks/native-gaussian.wl`
