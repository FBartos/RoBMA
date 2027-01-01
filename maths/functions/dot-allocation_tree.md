<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Variance from root to block

Records both the expression for each variance and the splits used to obtain it.

| | |
| --- | --- |
| Function | `.allocation_tree()` in [R/allocation.R](../../R/allocation.R) |
| Refers to | [`.kernel_plan()`](dot-kernel_plan.md), [`.split_variance()`](dot-split_variance.md) |
| Referred to by | [`.evaluate_components()`](dot-evaluate_components.md), [`.kernel_plan()`](dot-kernel_plan.md) |
| Name also occurs in | `.kernel_plan()` |

## Model and estimand of the block variance multiplier

Given root SD $`t_r`$, each child receives its assigned variance,
possibly removed by a gate. For a block $`j`$ on path $`P_j`$,
the variance scale before the coefficient split is

```math
t_r^2 m_j,\qquad m_j=\prod_{e\in P_j} n_e w_e I_e.
```

Here $`w_e`$ is a local fraction, $`I_e`$ is one unless closed,
and $`n_e`$ is the declared variance multiplier (one for total variance).

## Derivation

1. `.allocation_roots()` and this function pass block declarations
   and one SD slot per key to `BayesTools::bt_allocation_tree()`.
   Follow parents to identify each independent SD. Uncovered blocks
   with their own SD start with multiplier one.
2. Without explicit splits, a shared root uses [`.split_variance()`](dot-split_variance.md)
   across formulas, then within each formula across its groups.
   Thus a formula with $`k`$ groups among $`F`$ formulas assigns
   mean fraction $`1/(Fk)`$ to each group.
3. For each declared root start `walk` at one. Multiply `weight` by
   the local share, gate and `node$multiplier` to obtain `amount`.
   Pass it to the next split or store it in `values` with its `paths`.
   `within` reserves coefficient splits for [`.kernel_plan()`](dot-kernel_plan.md).

## What must not change

Closing a parent zeros every descendant. No sibling gains that variance.

## Decisions

None recorded

## Checks

`tests/testthat/test-milestone6-allocations.R` and `tests/testthat/test-maths-declared-priors.R`.
