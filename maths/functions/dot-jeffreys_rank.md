<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Rank for the Jeffreys constant

Determines how many directions contribute information at large SD.

| | |
| --- | --- |
| Function | `.jeffreys_rank()` in [R/jeffreys.R](../../R/jeffreys.R) |
| Refers to | [`jeffreys::log_density()`](jeffreys__log_density.md) |
| Referred to by | [`.jeffreys_code()`](dot-jeffreys_code.md) |
| Name also occurs in | `.resolve()` |

## Model and estimand of the random covariance rank

For each supported state use $`r=\mathrm{rank}(T)`$ at positive
SD, with separate ranks at zero, interior and unit shares of two
intercepts. The constant in [`jeffreys::log_density()`](jeffreys__log_density.md) requires
$`r>0`$. If every kernel vanishes, the empty loading list causes
a generic error before the prior can be evaluated.

## Derivation

1. For positive weights on positive semidefinite covariances the
   null space of the sum is the intersection of their null spaces,
   by nonnegativity of each quadratic form. Thus concatenate the
   active column spaces. With nonsingular coefficient correlation
   the design span likewise suffices.
2. `.jeffreys_loadings()` drops excluded kernels, rescales nonzero
   kernels by their largest absolute entries and concatenates them.
   For ordinary clusters the span is full except at pure between
   variation, when group indicators suffice.
3. Positive diagonal row scales preserve rank, so omit them here.
   In `.informs_tau()` their orientation matters, so multiply by
   $`\exp(z_i^\top b-\max_j z_j^\top b)`$ instead.
   Sum QR ranks (tolerance $`10^{-9}`$) across `partition`.

## Decisions

None recorded

## Checks

`tests/testthat/test-jeffreys.R` and `tests/testthat/test-maths-declared-priors.R`.
