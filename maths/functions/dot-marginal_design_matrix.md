<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Scale and random design rows at a location setting

Constructs a row for a model whose coding can differ from the location model.

| | |
| --- | --- |
| Function | `.marginal_design_matrix()` in [R/marginal.R](../../R/marginal.R) |
| Refers to | [`.marginal_design_sd()`](dot-marginal_design_sd.md) |
| Referred to by | [`.marginal_design_sd()`](dot-marginal_design_sd.md), [`.marginal_plan_q()`](dot-marginal_plan_q.md) |
| Name also occurs in | `.marginal_design_sd()`, `.marginal_plan_q()` |

## Model and estimand of a matched design row

For a location grid setting, retain its active predictors, hold other
numeric inputs at training means and give other factor levels equal weight.
If a numeric logical setting $`x`$ meets a two-level logical design,
its row is $`(1-x)X_{\rm FALSE}+xX_{\rm TRUE}`$.

## Derivation

1. `.marginal_columns()` lists the data columns that the location grid fixes:
   those that the term reads, such as `x` for `log(x)`, and those of the
   numeric nuisance predictors, at their means. `.marginal_design_spec()` sets these columns
   of `d$inputs` to the values in `row_data` and evaluates the predictors of
   `d` from them. Other numeric columns are at their training means. It collects
   nuisance factors in `average`, also those made from columns that are not fixed, and
   numeric settings for logical factors in `logical_values`.
2. Expand one such factor at a time. Distributivity gives products
   of the interpolation weights for interactions. At each leaf,
   `BayesTools::bt_design_at()` evaluates `d` at `df` with `average`.
   For an SD regression [`.marginal_design_sd()`](dot-marginal_design_sd.md) enumerates nuisance
   levels itself to apply the exponential before averaging.

## What must not change

The location and the heterogeneity of a row use the same values of the data columns,
whatever functions of them each formula has.

## Decisions

None recorded

## Checks

`tests/testthat/test-marginal-pi.R`
