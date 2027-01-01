<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Inclusion along an allocation path

| | |
| --- | --- |
| Function | `.bind_allocation_gates()` in [R/allocation.R](../../R/allocation.R) |
| Refers to | none |
| Referred to by | [`.resolve()`](dot-resolve.md) |
| Name also occurs in | `.resolve()` |

## Model and estimand of the allocation gates

A gated child has $`I_e\sim\mathrm{Bernoulli}(p_e)`$. Its path
is active when $`\prod_{e\in P_j}I_e=1`$.

## Derivation

Set `priors` and `nulls` to points at one and zero with weights
`p` and `1-p`, and keep every gate in `gate_paths` even though
`switches` identifies only the last gate of each path.

## Decisions

None recorded

## Checks

`tests/testthat/test-hypothesis-allocations.R`.
