<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Variance shares of siblings

Constructs the beta coordinates used for a split and the marginal law of each child.

| | |
| --- | --- |
| Function | `.split_variance()` in [R/allocation.R](../../R/allocation.R) |
| Refers to | none |
| Referred to by | [`.allocation_tree()`](dot-allocation_tree.md) |
| Name also occurs in | `.allocation_tree()`, `.component_scale_kernels()` |

## Model and estimand of a Dirichlet split

For $`K`$ children of one parent let $`w_j`$ be the fraction
of its variance assigned before gating. In label order the joint law is

```math
p(w)=\frac{\Gamma(A_1)}{\prod_{j=1}^K\Gamma(\alpha_j)}\prod_{j=1}^K w_j^{\alpha_j-1},\qquad A_j=\sum_{k=j}^K\alpha_k,\qquad w_K=1-\sum_{j<K}w_j.
```

The density is on the first $`K-1`$ simplex coordinates.

## Derivation

**Step 1.** `.allocation_alpha()` passes `weights` and `labels` to
`BayesTools::bt_allocation_weights()` for ordered concentrations
`alpha`, one per child by default.

**Step 2.** Start with $`R_1=1`$ (`remaining`). Set $`w_j=R_j b_j`$
(`values`) and $`R_{j+1}=R_j(1-b_j)`$. The last share is
$`R_K`$, also giving one for a single child.

**Step 3.** The derivative of the first shares with respect to the fractions
is triangular with determinant $`\prod_{j<K}R_j`$. Substitution
gives the independent priors in `laws`, since each $`1-b_j`$
enters every later share and all later diagonal derivatives.

```math
p(b)=\prod_{j<K}\frac{b_j^{\alpha_j-1}(1-b_j)^{A_{j+1}-1}}{B(\alpha_j,A_{j+1})}.
```

**Step 4.** Putting child $`j`$ first gives its marginal in `children`,
$`\mathrm{Beta}(\alpha_j,A_1-\alpha_j)`$ for $`K>1`$.

## What must not change

The fractions are independent. The shares sum to one and are dependent.

## Decisions

None recorded

## Checks

`maths/checks/allocation.wl` and `maths/checks/allocation-marginals.wl`.
`tests/testthat/test-maths-declared-priors.R` and `tests/testthat/test-maths-declared-priors-allocation.R`.
