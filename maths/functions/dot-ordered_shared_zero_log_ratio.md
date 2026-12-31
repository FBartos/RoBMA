<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Ratio of two allocation averages

This helper evaluates two likelihood averages at replacement totals.
There is no current caller in the package.

| | |
| --- | --- |
| Function | `.ordered_shared_zero_log_ratio()` in [R/density-ordered-support.R](../../R/density-ordered-support.R) |
| Refers to | [`.conditional_loglik()`](dot-conditional_loglik.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of the allocation ratio

For a Dirichlet allocation the mass on nonzero weights has a beta prior
with shapes $`A>1,B>0`$. At fixed replacement totals and nuisance
coordinates, compute the log ratio of likelihood averages under
$`\mathrm{Beta}(A-1,B)`$ and $`\mathrm{Beta}(A,B)`$.
The broader inferential purpose remains `Not stated`.

## Derivation

**Step 1.** Hold relative shares fixed. At each replacement total $`T'_j`$,
the change in location or log SD is

```math
X_j[T'_j(w_0+u(w_1-w_0))-T_jP_{\rm cur}].
```

Without `T_override` set the focal total to zero. Write $`L(u)`$
for the resulting likelihood from [`.conditional_loglik()`](dot-conditional_loglik.md).

**Step 2.** `BayesTools::bt_beta_quad_nodes()` takes shapes $`A-1,B`$ for
`n_num` and $`A,B`$ for `n_den`, each with order 32. Subtract
log weighted sums, centering each at its own maximum.

```math
\log R=\log\int_0^1 L(u)b_{A-1,B}(u)\,du-\log\int_0^1 L(u)b_{A,B}(u)\,du.
```

Without other consumers or overrides the likelihood is constant
in $`u`$, so the difference vanishes.

## What must not change

Both beta laws are normalized. The ratio excludes the inverse moment
factor $`(A+B-1)/(A-1)`$.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-ordered-tests.R`.
