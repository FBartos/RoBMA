<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reliability of a likelihood-aware point ordinate

Translates the evidence from `BayesTools::bt_ordinate()` into a status,
warnings and a precision grade for each requested point.

| | |
| --- | --- |
| Function | `.density_diagnostics_row()` in [R/density-evaluate.R](../../R/density-evaluate.R) |
| Refers to | none |
| Referred to by | [`.ordinate_result()`](dot-ordinate_result.md) |
| Name also occurs in | `.ordinate_result()` |

## Model and estimand of ordinate precision

For posterior density estimate $`\widehat d>0`$ under the selected
event, the relative Monte Carlo error is
$`\mathrm{SE}(\widehat d)/\widehat d`$. The row selection error
measures subsampling of the available continuous draws. Both are
conditional on the fitted proposal and omit prior uncertainty.

## Derivation

1. Read `relative_mcse`, `sampling_relative_mcse`, effective count,
   active mass, log ordinate and normalization diagnostics from
   `result`. The sampling fraction is $`|I|/N_C`$ for evaluated IDs
   $`I`$ and `eligible` count $`N_C`$. With nonnegative contributions
   $`D_i`$, the largest share is $`\max_i D_i/\sum_i D_i`$.
   A subset of active mixture rows uses a bound adding relative
   mass and active-branch errors. The sampling error is assessed separately.
2. A missing computation or nonpositive or nonfinite height is
   unavailable. Distinguish underflow by a finite log height.
   For qCMDE warn at normalization error $`0.025`$ and reject at
   $`0.05`$. For IWMDE use $`0.05`$ and $`0.10`$. Quadrature
   change uses $`0.025`$ and $`0.05`$ for both methods.
3. Both errors must be finite and at most `target_relative_mcse`.
   Warn also for relative error at least $`0.05`$ or nonfinite,
   effective count or finite term count below 100, a largest share
   at least $`0.20`$, a missed component or a proposal fallback.
   `bf_grade_met` requires both targets, status `ok`, no warning
   and uncertainty assessed without the subset mass bound.

## What must not change

Retain precision warnings even for available ordinates. Rejection
and a missed precision target have different consequences.

## Decisions

None recorded

## Checks

`tests/testthat/test-density.R` and `tests/testthat/test-maths-scalar-tests.R`.
