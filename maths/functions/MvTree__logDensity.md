<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The tree Gaussian likelihood

Integrates the branch increments and study effects of [`.grouped_graph()`](dot-grouped_graph.md).

| | |
| --- | --- |
| Function | `MvTree::logDensity()` in [src/selection_jags.cpp](../../src/selection_jags.cpp) |
| Refers to | [`.grouped_graph()`](dot-grouped_graph.md), [`MvGrouped::logDensity()`](MvGrouped__logDensity.md) |
| Referred to by | none |
| Name also occurs in | `src/mv_postfit.cpp`, `src/selection_jags.cpp` |

## Model and estimand of the tree Gaussian likelihood

`drmmv_tree` returns the joint log density for [`MvGrouped::logDensity()`](MvGrouped__logDensity.md)
when $`R_{ij}`$ is shared path length. Given the variance components,
independent Gaussian increments have variance $`w_3 l_j`$ on branch
$`j`$, plus $`w_2`$ at tips. A study contributes one shared standard
normal times $`\sqrt{w_1}`$. Row noise has variance $`D_{ii}=v_i+w_0`$.

## Derivation

**Step 1.** Write $`r=x-\mu=Fu+\epsilon`$, with `u` here denoting node values
and standard study effects. Each row of $`F`$ reads its tip and
scaled study, omitting absent effects. Shared increments give precisely
the covariance $`w_3 R`$ between tips.

**Step 2.** `MvTree::factor()` builds precision $`P`$ from unit study diagonals
and $`(u_j-u_{\rm parent})^2/\mathrm{step}_j`$ for active increments.
An absent parent has value zero. A retained root includes its
stem variance $`w_3 l_j`$. The triangular map to increments has
unit determinant, so $`-\log|P|=\sum_{j:\mathrm{step}_j>0}\log\mathrm{step}_j`$.
Unused unit precisions cancel. At $`w_3=0`$ active tips stand alone.

**Step 3.** Complete the square with $`B=P+F^\top D^{-1}F`$ and `rhs`
$`h=F^\top D^{-1}r`$. Integration cancels the latent normal constants.

```math
\ell=-\tfrac12[m\log(2\pi)+\log|D|-\log|P|+\log|B|+r^\top D^{-1}r-h^\top B^{-1}h].
```

**Step 4.** `SparseLDL::factor()` eliminates each pivot $`d`$ with column
below it $`a`$, subtracting $`aa^\top/d`$ from the remaining
matrix. The sum of log pivots is `inner`. In the same order
`SparseLDL::quadratic()` accumulates squared forward solutions divided
by pivots, giving the last term to subtract from `quad`.

## What must not change

A study shared across tips couples their precision equations. Preserve
the determinant contribution of every active branch.

## Decisions

None recorded

## Checks

* `tests/testthat/test-mv-fastpaths.R`
* `maths/checks/native-gaussian.wl`
