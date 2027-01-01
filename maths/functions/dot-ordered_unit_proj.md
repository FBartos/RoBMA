<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Projection of ordered increments

[`.ordinate_plan()`](dot-ordinate_plan.md) and the joint density plans use these shares and
contrast slopes to reconstruct the displayed draws.

| | |
| --- | --- |
| Function | `.ordered_unit_proj()` in [R/density-ordered-support.R](../../R/density-ordered-support.R) |
| Refers to | [`.ordinate_plan()`](dot-ordinate_plan.md) |
| Referred to by | [`.ordinate_plan()`](dot-ordinate_plan.md) |
| Name also occurs in | `.ordered_joint_tu_plan()`, `.ordered_joint_uv_zero_plan()`, `.ordinate_plan()` |

## Model and estimand of an ordered projection

For signed total $`T`$, fixed or Dirichlet fractions $`P_j`$ on the
simplex give increments $`T P_j`$. The slope of contrast $`c`$
in the total is $`s=\sum_j c_jP_j`$, including when $`T=0`$.
For crossed ordered factors the increment fraction is the product of
the corresponding factor fractions.

## Derivation

**Step 1.** `.ordered_contrast_info()` adds weights of aliases, then passes each
ordered unit and the combined weights to `BayesTools::bt_ordered_contrast()`
to reduce the contrast. It separates remaining scalar weights, marks
shared allocations and flags crossed random factors.

**Step 2.** `.ordered_unit_shares()` reads fixed or stored fractions, multiplying
aligned factors for interactions. For stick logits `L`, the fraction
taken at step $`j`$ is $`b_j=(1+\exp(-L_j))^{-1}`$. Hence

```math
\log P_j=\log b_j+\sum_{k<j}\log(1-b_k),\qquad b_{\rm last}=1.
```

**Step 3.** For nonzero weights of one sign, `log_abs_s` sums the terms
$`\log P_j+\log|c_j|`$ by log-sum-exp. Mixed signs require the
signed dot product. `.ordered_subset_rel_shares()` divides each
group by its own sum, subtracting its largest log share first when
available. An empty mass uses the group's normalized concentrations.

## What must not change

Treat the allocation as a primitive. Dividing by a sampled total would
lose it when that total vanishes.

## Decisions

None recorded

## Checks

`tests/testthat/test-ordered-levels.R`.
