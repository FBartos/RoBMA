<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Studies conducted behind the published ones

Extrapolation of [`.z_slices()`](dot-z_slices.md) and [`as_zplot.brma()`](as_zplot.brma.md) for models with a general selection plan.

| | |
| --- | --- |
| Function | `.z_conducted()` in [R/zplot.R](../../R/zplot.R) |
| Refers to | [`.z_cluster()`](dot-z_cluster.md), [`.z_slices()`](dot-z_slices.md), [`.z_unit()`](dot-z_unit.md), [`as_zplot.brma()`](as_zplot.brma.md) |
| Referred to by | [`.z_slices()`](dot-z_slices.md), [`.z_unit()`](dot-z_unit.md), [`as_zplot.brma()`](as_zplot.brma.md) |
| Name also occurs in | `.z_slices()`, `as_zplot.brma()` |

## Model and estimand of the conducted studies

Before publication $`Y=C+U`$ with retained variation $`C\sim N(m,H)`$, which includes the sampling errors if
selection conditions on them, and integrated variation $`U\sim N(0,I)`$. The estimates of a publication unit $`g`$
are published together with probability $`A_g(c)=E[W_g(Y)|C=c]`$ relative to the reference weight one. A published
unit with context $`c`$ represents $`1/A_g(c)`$ conducted ones. The intensity of z scores of the conducted
estimates is

```math
r_i(z)=E_C\left[\frac{f_{Z_i|C}(z)}{A_{g(i)}(C)}\right].
```

It gives the mean mass $`w=k^{-1}\sum_i\int r_i`$ and the discovery rate $`\sum_i\int_{|z|>t}r_i/\sum_i\int r_i`$
of each posterior draw.

## Derivation

1. Under product selection, estimates that share integrated variation form a unit. Under the rule "best" the unit is the
   publication group. A unit follows from the model and not from the values of a draw, so that a heterogeneity of zero
   does not split a study. The published law is normalized given $`C`$, so that $`C`$ keeps its
   distribution $`N(m,H)`$ among the published units.
2. Exempt estimates and branches without selection have $`A=1`$ and a normal intensity with the total variance.
3. A unit of one estimate depends on $`C_i\sim N(m_i,H_{ii})`$ only. `C_rm_z_cluster` integrates over it as in
   [`.z_cluster()`](dot-z_cluster.md). Without integrated variation $`A`$ is a step function. An SD of $`10^{-5}`$ of the retained
   SD gives its limit.
4. For larger units `.selection_eval_block()` gives $`\log A_g`$ at $`c=m+Lu`$ with $`LL'=H`$ from
   `.pivoted_roots()`. [`.z_unit()`](dot-z_unit.md) averages over $`u`$.

## What must not change

Do not count a unit more often than its estimates are published together. Do not average over a few random
contexts in each draw. The ratio of two such averages is biased, also if there are many draws.

## Decisions

`2026-12-31-zplot-describes-conducted-studies`

## Checks

* `tests/testthat/test-zplot-conducted.R`
