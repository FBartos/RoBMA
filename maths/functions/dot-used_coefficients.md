<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reduced design for exchangeable random coefficients

Reduces retained innovations in [`.selection_plan()`](dot-selection_plan.md) for independent groups.

| | |
| --- | --- |
| Function | `.used_coefficients()` in [R/selection-plan.R](../../R/selection-plan.R) |
| Refers to | [`.selection_plan()`](dot-selection_plan.md) |
| Referred to by | none |
| Name also occurs in | `.selection_plan()` |

## Model and estimand of the retained coefficient covariance

For independent groups with Gaussian coefficients of covariance
$`k_g C`$, preserve each contribution covariance
$`k_g Z_g C Z_g^\top`$ while dropping unused coordinates.
The reduction requires exchangeability of $`C`$ for every draw.

## Derivation

1. `.merge_kernels()` groups equal expressions in
   $`C=\sum_q a_q E_q`$, replacing their terms by
   $`a_q\sum_{r:a_r=a_q} E_r`$ once per distinct expression.
2. If each merged matrix has constant diagonal and constant off-diagonal,
   $`P C P^\top=C`$ for any permutation. Reorder columns separately
   in each group to put `used` columns first.
3. Zero columns vanish in the quadratic form. Keep the leading principal
   block of size at least two and at least the largest number used.

## What must not change

Group-specific permutations require independent groups. Keep the original design when the covariance can distinguish coordinates.

## Decisions

None recorded

## Checks

* `tests/testthat/test-mv-fastpaths.R`
