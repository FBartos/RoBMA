<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Location with the PET or PEESE term

Adds the regression adjustment for publication bias to the location of each row.

| | |
| --- | --- |
| Function | `.bias_shift()` in [R/evaluate.R](../../R/evaluate.R) |
| Refers to | none |
| Referred to by | [`.cluster_terms()`](dot-cluster_terms.md), [`.normal_log_rows()`](dot-normal_log_rows.md), [`.selection_frame()`](dot-selection_frame.md), [`.selection_z_density()`](dot-selection_z_density.md) |
| Name also occurs in | `.cluster_terms()`, `.mv_group_scores()`, `.mv_terms()`, `.normal_log_rows()`, `.observed_location()`, `.ordinate_plan()`, `.row_pure_gaussian_info()`, `.selection_frame()`, `.selection_z_density()`, `.z_cluster()`, `.z_conditional_selected()`, `.z_conducted_batch()`, `predict.brma()` |

## Model and estimand of the PET and PEESE location

For one posterior draw, row $`i`$ with standard error $`\mathrm{se}_i`$ has the location

```math
m_i = \mu_i + s\, \beta_{\mathrm{PET}}\, \mathrm{se}_i \quad \mathrm{or} \quad m_i = \mu_i + s\, \beta_{\mathrm{PEESE}}\, \mathrm{se}_i^2,
```

where $`\mu_i`$ is the location before this shift and $`s \in \{-1, 1\}`$ is the expected
direction of the effect. Rows declared exempt from bias keep $`m_i = \mu_i`$.

## Derivation

Add the signed slope times the row's `offset`, setting the offset to zero for exempt rows.

## What must not change

* PET multiplies the standard error, and PEESE its square.
* $`\mu_i`$ is the bias-adjusted location and is reported without the shift. Residuals for the shrinkage of effects, also of bias-adjusted ones, subtract the shifted location of the observed estimates.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-selection.R` and `tests/testthat/test-maths-selection-graph.R`
