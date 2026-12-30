<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Shared coordinates for two cumulative weight priors

Used by [`.bias_code()`](dot-bias_code.md) when `.nested_weights()` finds a unique eligible pair.

| | |
| --- | --- |
| Function | `.nested_graph()` in [R/nested-weights.R](../../R/nested-weights.R) |
| Refers to | [`.bias_code()`](dot-bias_code.md), [`wf_cumulative()`](wf_cumulative.md) |
| Referred to by | [`.bias_code()`](dot-bias_code.md) |
| Name also occurs in | `.bias_code()` |

## Model and estimand of nested weight spacings

The coarse branch has three spacings with a uniform Dirichlet law.
The fine branch splits the first interval and has its own uniform
four-spacing Dirichlet law. Preserve both laws of [`wf_cumulative()`](wf_cumulative.md)
and the categorical branch probabilities.

## Derivation

**Step 1.** Let `nestedA` $`=A`$ be the sum of the last two spacings.
Dirichlet aggregation gives $`A\sim\operatorname{Beta}(2,1)`$ for
coarse and $`\operatorname{Beta}(2,2)`$ for fine. Conditional on
the sum, each two-cell split is uniform. Use independent uniforms
`nestedV` $`=V`$ and `nestedU` $`=U`$.

**Step 2.** The two tails are $`A,AV`$. The extra fine tail is
$`A+(1-A)U`$. Differencing yields the free spacings

```math
D_{\rm coarse}=(A(1-V),AV),\qquad D_{\rm fine}=((1-A)U,A(1-V),AV).
```

**Step 3.** The last two coordinates have absolute Jacobian $`A`$ in
$`(A,V)`$. The extra derivative in $`U`$ multiplies this by
$`1-A`$. Dividing the beta densities by these determinants gives

```math
\frac{2A}{A}=2!,\qquad\frac{6A(1-A)}{A(1-A)}=3!.
```

These are the normalized uniform simplex densities. Unused uniforms
integrate to one, including `nestedA` outside the pair.

## What must not change

Sharing coordinates requires the branch-dependent law of the tail sum. Only the leading split of unit-concentration one-sided priors uses it.

## Decisions

None recorded

## Checks

* `maths/checks/selection-identities.wl`
* `tests/testthat/test-nested-weights.R`
