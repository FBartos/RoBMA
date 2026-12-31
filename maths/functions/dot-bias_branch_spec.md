<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior coordinates for a publication branch

`.bias_bridge_spec()` collects these laws and the branch probabilities.

| | |
| --- | --- |
| Function | `.bias_branch_spec()` in [R/evidence.R](../../R/evidence.R) |
| Refers to | none |
| Referred to by | [`.bias_bridge_coordinates()`](dot-bias_bridge_coordinates.md) |
| Name also occurs in | `.bias_bridge_spec()` |

## Model and estimand of the publication prior in the bridge

Conditional on branch `j`, retain the active mechanism's laws, including
point slopes. Only free coordinates enter the proposal. Inactive slopes
are zero. Without selection the weights are one.

## Derivation

**Step 1.** Keep the active PET or PEESE law. For selection, `map` identifies
each global bin's local index. Fixed weights contribute no coordinates.
Independent weights retain their specified raw or log prior scale
with the reference weight fixed to one.

**Step 2.** For cumulative weights let $`D\sim\mathrm{Dirichlet}(\alpha_1,\ldots,\alpha_K)`$
and $`\omega_k=\sum_{j=k}^K D_j`$. Set
$`r_k=\omega_{k+1}/\omega_k`$, so $`\omega_1=1`$ and
$`D_k=(1-r_k)\prod_{l<k}r_l`$ for $`k<K`$.

**Step 3.** The derivative of the first $`K-1`$ masses with respect to the ratios
is lower triangular with diagonal $`-\omega_k`$. Multiplying the
Dirichlet density by $`\prod_{k<K}\omega_k`$ yields

```math
\prod_{k<K}\frac{r_k^{A_{k+1}-1}(1-r_k)^{\alpha_k-1}}{B(A_{k+1},\alpha_k)},\qquad A_j=\sum_{l=j}^K\alpha_l.
```

The beta constants telescope to the Dirichlet constant. Pass each
shape pair in this order to `BayesTools::prior()`.

## What must not change

Use the marginal law of the chosen mechanism even when fitting coupled
nested partitions. Do not assign multiple priors to repeated bins.

## Decisions

None recorded

## Checks

`maths/checks/sampling-graph.wl`, `tests/testthat/test-evidence.R` and
`tests/testthat/test-milestone6-product-bridge.R`
