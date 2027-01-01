<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Unit information for prior scales

Chooses the scale used to calibrate default effect and heterogeneity priors.

| | |
| --- | --- |
| Function | `.unit_sd()` in [R/request.R](../../R/request.R) |
| Refers to | none |
| Referred to by | [`.resolve()`](dot-resolve.md) |
| Name also occurs in | `.resolve()` |

## Model and estimand of the unit information SD

Use the reference SD $`U`$ of one information unit on the fitted
effect scale. A supplied positive value takes precedence. The declared
reference values are $`\sqrt{2}`$ for SMD, one for Fisher Z and
two for log OR, RR, IRR and HR.

## Derivation

**Step 1.** For a common unit variance $`U^2`$, row variance
$`U^2/n_i`$ supplies precision $`n_i/U^2`$. Equating total
marginal precisions gives the calibration of Röver et al. (2021,
equation 6) for measures without a fixed reference.

```math
U=\sqrt{\frac{\sum_i n_i}{\sum_i \mathrm{se}_i^{-2}}}.
```

**Step 2.** Pass retained `se` and complete `ni` to `estimate_unit_information_sd()`.
Without complete sizes leave the scale unspecified.

## What must not change

This prior calibration uses marginal standard errors even with known
dependence. The likelihood still uses the full sampling covariance.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-declared-priors.R`.
