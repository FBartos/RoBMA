<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Scale and random design rows at a location setting

Constructs a row for a model whose coding can differ from the location model.

| | |
| --- | --- |
| Function | `.marginal_design_matrix()` in [R/marginal.R](../../R/marginal.R) |
| Refers to | [`.grid()`](dot-grid.md), [`.marginal_design_sd()`](dot-marginal_design_sd.md) |
| Referred to by | [`.grid()`](dot-grid.md), [`.marginal_design_sd()`](dot-marginal_design_sd.md), [`.marginal_plan_q()`](dot-marginal_plan_q.md) |
| Name also occurs in | `.grid()`, `.marginal_design_sd()`, `.marginal_plan_q()` |

## Model and estimand of a matched design row

For a location grid setting, retain its active predictors, hold other
numeric inputs at training means and give other factor levels equal weight.
A logical column that only functions read, such as `I(z * flag)`, has its training mean $`x`$ and the row
$`(1-x)X_{\rm FALSE}+xX_{\rm TRUE}`$.

## Derivation

1. `columns` are the data columns that the term reads, such as `x` for `log(x)`.
   `.marginal_design_spec()` sets them to the values in `row_data` and evaluates the
   predictors of `d` from them. Other numeric columns are at their training means.
   `.averaged_factors()` selects the other factors for `average`, by the same rule as in
   [`.grid()`](dot-grid.md), and the means of logical columns are in `logical_values`.
2. A factor of `average` that a function also reads, as in `flag + I(z * flag)`, needs the rows of
   all levels with equal weight. The function has no contrast that `bt_design_at()` could average.
3. Expand one logical column at a time. Distributivity gives products
   of the interpolation weights for interactions. At each leaf,
   `BayesTools::bt_design_at()` evaluates `d` at `df` with `average`.
   For an SD regression [`.marginal_design_sd()`](dot-marginal_design_sd.md) enumerates nuisance
   levels itself to apply the exponential before averaging.

## What must not change

The location and the heterogeneity of a row use the same values of the data columns,
whatever functions of them each formula has. Outside of its own term, a logical
predictor that is a factor in one formula and only part of a function such as
`I(z * flag)` in the other one is an exception: the first gives its levels equal weight,
the second uses its training mean.

## Decisions

None recorded

## Checks

`tests/testthat/test-marginal-pi.R`
