<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# SDs and shares after allocation gates

Builds the prior branches and posterior row sets used in scalar hypotheses and prior displays.

| | |
| --- | --- |
| Function | `.allocation_cases()` in [R/hypothesis-allocation.R](../../R/hypothesis-allocation.R) |
| Refers to | [`.allocation_share()`](dot-allocation_share.md), [`.scalar_prior()`](dot-scalar_prior.md) |
| Referred to by | [`.block_target()`](dot-block_target.md), [`.scalar_target()`](dot-scalar_target.md) |
| Name also occurs in | `.allocation_state()`, `.block_target()`, `.scalar_quantity()`, `hypothesis_quantities.brma()` |

## Model and estimand of a retained variance allocation

Let $`T`$ be the SD of the selected root. At each split $`s`$,
draw independent Dirichlet proportions $`W_s`$, with declared variance
factor $`m_s`$ and active children $`A_s`$ determined by the gates.
With `gate_action = "remove"` a child retains
$`Q_{sj}=W_{sj}\mathbf{1}_{j\in A_s}`$. Closed children lose their variance.
For a path to block $`b`$ its scale variance is

```math
V_b=T^2\prod_{(s,j)\in b}m_s Q_{sj}.
```

A realized total is the sum of retained variances in its tree, and its SD
is the square root. A global share divides a subtree sum by the retained
total. A local share divides by the retained sum at its named split.
Shares require a positive denominator.

## Derivation

**Step 1.** `.allocation_axis()` binds `steps`, `terminal` and `sd` to the declared
split and root. Products of variance factors give `dimensions`. A common
factor cancels in a share. Different factors or gates below the split
can invalidate a simple beta sum and are rejected here.

**Step 2.** Enumerate the relevant distinct gates once. For indicators $`g_i`$,
inclusion probabilities $`\pi_i`$, and root mixture weight $`w_k`$,

```math
p_{gk}=w_k\prod_i\pi_i^{g_i}(1-\pi_i)^{1-g_i}.
```

`sub_prob` is this prior mass. `sub_rows` matches both the gate pattern
and sampled mixture choice. Select the alternative or null SD law accordingly.

**Step 3.** For an SD keep ancestor fractions. For a local share check the ancestors
are active but cancel their common scale. Normalize over active siblings
at the share denominator. [`.allocation_share()`](dot-allocation_share.md) gives each beta ratio.
At a terminal split include the
sum of active weights. A closed path gives zero unless the denominator
itself vanishes, in which case omit the share.

**Step 4.** For SDs use `slope` $`\sqrt{\prod_s m_s}`$ and let `.append_share()`
attach each square-root factor once. For shares start from one. Set
`power` to two for variance or a product of proportions. A single share
can instead use its beta law directly, preserving its boundary density.

**Step 5.** Conditional SDs require root and path inclusion and retain any spike
inside the included prior. Conditional shares require positive root
variance, an active target and a competing active fraction. Unconditional
shares retain defined zeros and ones. [`.scalar_prior()`](dot-scalar_prior.md) normalizes the
retained masses. Posterior tests restrict the same rows.

## What must not change

An unrelated sibling gate cannot remove a local share. A separate allocation
has its own realized total. Do not equate the SD before switching with the retained SD.
The internal redistribution branch rescales surviving weights to sum to one,
but `.validate_random_ownership()` rejects that declaration.

## Decisions

None recorded

## Checks

* `tests/testthat/test-hypothesis-allocations.R`
