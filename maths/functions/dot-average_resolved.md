<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Resolution of Gaussian gate scores

Chooses whether to form the collapsed quadratic on the declared scale.

| | |
| --- | --- |
| Function | `.average_resolved()` in [R/gaussian-average.R](../../R/gaussian-average.R) |
| Refers to | none |
| Referred to by | [`.average_layout()`](dot-average_layout.md) |
| Name also occurs in | `.average_layout()`, `.selection_gates()` |

## Model and estimand of the score screen

For response `y` and prior-scaled columns `X`, `low` bounds the
sampling variance below within each independent block. The test only
selects a sampler and never restricts a parameter.

## Derivation

1. Bound weighted squared norms by sums of row squares divided by `low`.
   Scale by the row count times machine precision for accumulation.
2. A ridge pivot has a unit prior contribution. For a scaled column
   $`x`$ and preceding columns $`A`$, its data part is
   $`x^\top(I+AA^\top)^{-1}x\ge\|x\|^2/(1+\|A\|_F^2)`$.
   Relative cancellation is therefore bounded both by one plus the
   column norm squared and by one plus the preceding sum of squares.
3. Bound the smaller quantity by omitting the largest column before
   summing `sizes`. Compare both this sum and the response bound to
   the working tolerance $`10^{-5}`$.

## What must not change

One large uncentred predictor need not cause cancellation. Removing it by subtraction can conceal the other columns.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
