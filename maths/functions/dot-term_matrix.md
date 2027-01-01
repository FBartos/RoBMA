<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# A coefficient or factor cell in the requested basis

Builds the linear contrasts used for tables, plots and hypotheses.

| | |
| --- | --- |
| Function | `.term_matrix()` in [R/marginal.R](../../R/marginal.R) |
| Refers to | none |
| Referred to by | [`.declared_operand()`](dot-declared_operand.md), [`.map_contributions()`](dot-map_contributions.md) |
| Name also occurs in | `.component_scale_display()`, `.fmt_scale_prior_lines()`, `.plot_root_values()`, `.prior_request()`, `.scale_display()`, `.target()` |

## Model and estimand of a reported term

Let $`B\beta`$ be the coefficients in the requested predictor units,
so that $`X_{\rm requested} B\beta=X_{\rm fit}\beta`$.
For term $`t`$, let $`S_t`$ select its rows and $`C_t`$ map its
contrast coordinates to named cells. The reported vector is
$`C_t S_t B\beta`$ before any contribution multipliers.

## Derivation

1. Use `basis` equal to the identity for fitted coordinates, otherwise
   `.original_basis()` obtains `BayesTools::bt_basis()` from `d`.
   Selecting `index` gives $`S_t B`$. A standalone SD uses weight one.
2. `.term_cells()` obtains `block` from `BayesTools::bt_term_cells()`
   for the design and term, retaining references when requested or
   needed for centered contrasts. Left multiplication expands cells.
   An absent block leaves the selected coordinates unchanged.
3. `.target()` uses the appropriate location or log-SD design and its
   coefficient IDs, or selects a direct random coordinate with unit
   weight. `.display()` projects the resulting rows with
   `.mapped_projection()` and marks fixed zero marginal rows included.

## What must not change

A treatment reference may be a structural zero. Keep its label when
testing a whole factor. An interaction can move a lower-order coefficient
on changing the origin.

## Decisions

None recorded

## Checks

`tests/testthat/test-restored-behaviour.R`
