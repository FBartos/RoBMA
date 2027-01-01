<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Scale regressions with flat effects

Checks for heterogeneity in directions left after integrating flat coefficients.

| | |
| --- | --- |
| Function | `.check_informed()` in [R/jeffreys.R](../../R/jeffreys.R) |
| Refers to | none |
| Referred to by | [`.check_improper()`](dot-check_improper.md) |
| Name also occurs in | `.check_improper()` |

## Model and estimand of residual information on the SD

Let $`Q`$ span the flat location columns with orthonormal columns.
For a Jeffreys SD $`t`$ and fixed scale slopes, does the likelihood
integrated over flat effects decay in $`t`$ in each prior state?

## Derivation

1. In orthogonal coordinates along and across `Q`, integrating
   the flat coefficients removes the first coordinates up to the
   constant $`|X_f^\top X_f|^{-1/2}`$ for full-rank flat design
   $`X_f`$. Only covariance on the residual space supplies decay.
2. For a random span `loadings`, `.informs_tau()` checks whether
   $`(I-QQ^\top)\,\mathrm{loadings}`$ has an absolute entry at
   least $`10^{-8}`$. Each surviving variance direction grows
   as $`t^2`$, giving one inverse power in the normal density.
   No surviving direction leaves the divergent $`dt/t`$ tail.
3. `.scale_states()` uses representative continuous slopes and
   atoms. `.joint_states()` combines terms with common inclusion
   within a term and distinct mixture choices per column. Above
   the enumeration limit use two representative states and flag
   incomplete coverage. `.jeffreys_shares()` includes endpoint atoms
   and uses one interior share for the common interior span.
4. For a heavy slope of magnitude $`b`$, sort by the signed predictor
   `z`. If the rows at the maximum are absorbed by the flat design,
   the next smaller predictor can leave a range of $`\log t`$
   of width proportional to $`b`$ before residual decay begins.
   Hence the first-moment check on each side and the repeat of
   `.informs_tau()` with only `largest` rows of the loadings kept.

## What must not change

A generic continuous slope is a rank probe. Because `.jeffreys_loadings()`
normalizes over all rows, a zero-loading row can suppress all informative
entries below the threshold and cause a false refusal.

## Decisions

None recorded

## Checks

`tests/testthat/test-jeffreys.R`.
