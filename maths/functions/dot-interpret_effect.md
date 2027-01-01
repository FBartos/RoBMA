<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior summaries in interpretation records

`interpret.brma()` summarizes transformed pooled draws and coefficient blocks.

| | |
| --- | --- |
| Function | `.interpret_effect()` in [R/introspection.R](../../R/introspection.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `interpret.brma()` |

## Model and estimand of the reported center

Let $`x_s`$ be draws of the displayed quantity, restricted to the
corresponding inclusion event when requested. Report their posterior
mean or median and quantiles at `probs`. By default an exponentiated
pooled effect uses a kernel mode on the transformed scale.

## Derivation

1. Average $`x_s`$ or take their sample median. An empty sample gives
   a missing center. The mode of a constant sample is its common value.
2. Otherwise `stats::density()` approximates
   $`\hat f(x)=(Sh)^{-1}\sum_s\varphi((x-x_s)/h)`$ on its default grid
   with bandwidth $`h`$. Return the first grid point attaining the maximum.
3. `.interpret_record()` stores the sample quantiles with interval level
   $`p_{\mathrm{upper}}-p_{\mathrm{lower}}`$ and the inclusion Bayes
   factor $`B`$ (posterior odds divided by prior odds). `interpret.brma()`
   matches bounds by row ID using `BayesTools::bt_table_rows()` and
   `BayesTools::bt_table_cells()`.
4. For evidence against inclusion, `.interpret_text()` displays $`1/B`$
   and reverses the inequality. Moderate and strong evidence require
   $`|\log B|`$ strictly above $`\log 3`$ and $`\log 10`$, respectively.

## What must not change

Use the intended draw population before taking nonlinear summaries.
Keep full precision and the inclusion direction in the records.

## Decisions

None recorded

## Checks

* `tests/testthat/test-introspection.R`
