<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Mean heterogeneity SD over nuisance levels

Evaluates one scale root per posterior draw at the marginal setting.

| | |
| --- | --- |
| Function | `.marginal_design_sd()` in [R/marginal.R](../../R/marginal.R) |
| Refers to | [`.marginal_design_matrix()`](dot-marginal_design_matrix.md) |
| Referred to by | [`.marginal_design_matrix()`](dot-marginal_design_matrix.md), [`.marginal_scale()`](dot-marginal_scale.md) |
| Name also occurs in | `.marginal_scale()` |

## Model and estimand of a marginal scale regression

For base SD $`b\ge 0`$, log-scale slopes $`\alpha`$ and design
row $`z_l`$ at nuisance cell $`l`$, the conditional SD is
$`b\exp(z_l^\top\alpha)`$. Over the Cartesian product of declared
levels, each cell has weight $`1/N`$. The SD used for prediction is

```math
\bar\tau=\frac{b}{N}\sum_{l=1}^N \exp(z_l^\top\alpha).
```

## Derivation

**Step 1.** `.marginal_design_spec()` supplies `avg`. With no averaged factors,
[`.marginal_design_matrix()`](dot-marginal_design_matrix.md) gives the single row and `eta` its dot
product with `draws` in columns `ids`. No slopes leaves `base`.

**Step 2.** For factors in `avg`, `.marginal_avg_components()` connects two
factors if both appear in a column of the predictor. Each column
is therefore constant over the grid (`fixed_ids`) or belongs to
one connected component. Write the predictor as
$`\eta_0+\sum_c\eta_c(l_c)`$ with $`N=\prod_c N_c`$.
Expanding a product of sums gives

```math
\bar\tau=b\exp(\eta_0)\prod_c\left[\frac{1}{N_c}\sum_{l_c}\exp\{\eta_c(l_c)\}\right].
```

**Step 3.** `strides` enumerates every level tuple once per component.
For each chunk and draw, subtract the maximum $`m`$ before
exponentiating. Then `chunk_lse` is
$`m+\log\sum_{l_c\ {\rm in\ chunk}}\exp(\eta_c(l_c)-m)`$.
Combine chunk sums on the log scale in `acc_lse`. Subtract
$`\log N_c`$ (`log(total_c)`) and add to `log_scale`.

**Step 4.** Multiply `base` by the exponential of `log_scale`. Set log shifts
to zero where the base is structurally zero.

## What must not change

Average SDs after exponentiation. Keep interacting factors together
and preserve zeros. The factorization uses uniform grid weights and
requires no independence assumption on the posterior slopes.

## Decisions

None recorded

## Checks

* `maths/checks/marginal-variance.wl`
* `tests/testthat/test-maths-marginal-means.R`
* `tests/testthat/test-marginal-pi.R`
