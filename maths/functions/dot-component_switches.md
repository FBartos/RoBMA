<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Formula inclusion in an averaged model

| | |
| --- | --- |
| Function | `.component_switches()` in [R/variance.R](../../R/variance.R) |
| Refers to | none |
| Referred to by | [`.resolve()`](dot-resolve.md) |
| Name also occurs in | `.resolve()` |

## Model and estimand of the formula switches

For a common slab SD $`t`$ and zero null, independent formulas
have independent prior switches $`I_f`$ with inclusion probability
$`a/(a+b)`$ for slab and null weights $`a,b`$. Block $`j`$
receives $`t^2m_j I_{f(j)}`$ after the slab allocation $`m_j`$.

## Derivation

Replace the common null with a point at one versus zero per formula,
map each kernel to its block and formula via `owner` and `owners`,
and multiply `expr` by that switch, retaining the original `shares`.

## What must not change

Nested groups of one formula share their switch. Surviving blocks
retain their original amounts.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-declared-priors.R`.
