<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Location at a marginal grid cell

Forms one common design for all draws, including the intercept grid.

| | |
| --- | --- |
| Function | `.grid()` in [R/marginal.R](../../R/marginal.R) |
| Refers to | [`.map_contributions()`](dot-map_contributions.md), [`.marginal_design_matrix()`](dot-marginal_design_matrix.md) |
| Referred to by | [`.declared_operand()`](dot-declared_operand.md), [`.marginal_design_matrix()`](dot-marginal_design_matrix.md), [`summary.marginal_means.brma()`](summary.marginal_means.brma.md) |
| Name also occurs in | `.printed_coefficients()`, `.target()`, `marginal_means.brma()` |

## Model and estimand of a marginal location

In a location regression with contributions $`\gamma_j=m_j\beta_j`$,
hold the term's inputs at setting $`u`$, which also determines all
functions of these inputs, such as `cut(x, breaks)` for a term `x`.
Set other continuous inputs
to training means and cross the other factors' declared levels in
$`\mathcal L`$. With fitted design row $`x(u,l)`$, the bias-adjusted
mean of true effects at this setting is

```math
\mu(u)=W(u)\gamma,\qquad W(u)=\frac{1}{|\mathcal L|}\sum_{l\in\mathcal L}x(u,l).
```

The empty product gives one setting. The intercept averages all factors.
There is no random deviation or sampling error in this location.

## Derivation

1. `BayesTools::bt_grid()` takes the design of `.reference_design()` and `term` and returns the
   settings in input units. Ordinary numeric settings are the training
   mean and one SD either side. For a column that a function in the location, scale or
   random formula reads, they are within the training range, or
   at one value for each level if a factor of this column has no level at one of these settings.
2. Pass `data` and the factors of `.averaged_factors()` to [`.marginal_design_matrix()`](dot-marginal_design_matrix.md).
   Linearity lets each draw use the same averaged design `X` even with
   interactions. `BayesTools::bt_grid_cells()` identifies the resulting rows.
3. `.target()` selects rows and calls [`.map_contributions()`](dot-map_contributions.md). The selected
   levels change which means are returned, leaving the averaging weights
   of each mean intact. `marginal_grid()` returns the data and joint
   draws only where no nuisance factor average needs a fictitious row.

## What must not change

Give levels equal weight regardless of their observed frequencies.
Use the complete predictor for a marginal mean and the named term alone
for a coefficient.

## Decisions

None recorded

## Checks

`tests/testthat/test-marginal-pi.R` and `tests/testthat/test-maths-marginal-means.R`
