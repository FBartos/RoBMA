<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Bounds of a continuous scalar projection

| | |
| --- | --- |
| Function | `.scalar_bounds()` in [R/scalar-evaluate.R](../../R/scalar-evaluate.R) |
| Refers to | none |
| Referred to by | [`.point_evidence()`](dot-point_evidence.md), [`.posterior_density()`](dot-posterior_density.md) |
| Name also occurs in | `.check_point_null()`, `.density_values()`, `.point_evidence()`, `.posterior_density()` |

## Model and estimand of scalar bounds

The raw continuous support envelope spans the smallest lower and
largest upper limits across eligible continuous branches. Isolated
fixed branches contribute no interval.

## Derivation

1. Sort affine images of the law endpoints. For a nonnegative root
   with limits $`l,h`$ and oriented share limits $`a_j,b_j`$,
   monotonicity gives $`[l\prod_j\sqrt{a_j},h\prod_j\sqrt{b_j}]`$.
   The split calculation uses only the first share and omits the
   offset of a moving root, so its interval can exclude valid draws.
2. Use the natural envelopes $`[-1,1]`$ for correlations,
   $`[0,1]`$ for a unit total and $`[0,\infty)`$ for a shifted
   SD. Take the range of the resulting intervals.

## What must not change

Apply the reporting transformation after bounding the raw scale.
These envelopes need not describe every gap in the support.

## Decisions

None recorded

## Checks

`tests/testthat/test-density.R`.
