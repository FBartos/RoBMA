<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Raw arm data and descriptive effect sizes

Prepare both the likelihood data and a normal approximation for displays.

| | |
| --- | --- |
| Function | `.count_data()` in [R/outcomes.R](../../R/outcomes.R) |
| Refers to | [`.count_graph()`](dot-count_graph.md) |
| Referred to by | none |
| Name also occurs in | `.resolve()` |

## Model and estimand of the descriptive count contrast

For independent binomial arms the target is the difference of log odds.
For independent Poisson arms it is the difference of log rates. Return
a continuity-corrected plug-in estimate `y` and approximate standard error `se`.

## Derivation

1. For OR, recover the event and nonevent counts $`a,b,c,d`$ from
   cells or arm totals. If any cell vanishes add one half to all four.
   With these `cells` the estimate is $`\log(ad/bc)`$.
   The logit derivative $`1/[p(1-p)]`$ and binomial proportion
   variance $`p(1-p)/n`$ give $`1/a+1/b`$ for arm one.
   Add independent arm variances to get $`\mathrm{se}^2=1/a+1/b+1/c+1/d`$.
2. For IRR add one half to both event counts if either vanishes.
   At fixed exposures $`t_j`$ use $`\log(x_1/t_1)-\log(x_2/t_2)`$.
   The log derivative and Poisson variance give $`x_j/x_j^2`$ per arm,
   hence $`\mathrm{se}^2=1/x_1+1/x_2`$.

## What must not change

`counts` retains the original events and totals or exposures for [`.count_graph()`](dot-count_graph.md).

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-sampling-graph.R`
