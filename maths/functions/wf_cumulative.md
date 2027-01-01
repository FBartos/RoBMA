<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Cumulative relative publication weights

Declares the monotone prior for [`prior_weightfunction()`](prior_weightfunction.md).

| | |
| --- | --- |
| Function | `wf_cumulative()` in [R/bias.R](../../R/bias.R) |
| Refers to | [`.bias_code()`](dot-bias_code.md), [`prior_weightfunction()`](prior_weightfunction.md) |
| Referred to by | [`.bias_code()`](dot-bias_code.md), [`.nested_graph()`](dot-nested_graph.md), [`.prior_weight_components()`](dot-prior_weight_components.md), [`.psma()`](dot-psma.md), [`prior_weightfunction()`](prior_weightfunction.md) |
| Name also occurs in | `prior_weightfunction()` |

## Model and estimand of cumulative weights

In increasing p-value order let $`D\sim\operatorname{Dirichlet}(\alpha)`$
with one spacing per bin. Define

```math
\omega_j=\sum_{k=j}^K D_k,\qquad \omega_1=1.
```

## Derivation

**Step 1.** The spacings are $`D_j=\omega_j-\omega_{j+1}`$ with
$`\omega_{K+1}=0`$. Their nonnegativity orders the weights.
Using free coordinates $`D_{2:K}`$ gives triangular Jacobian one.
Thus the density on the ordered region is

```math
\frac{\Gamma(\sum_j\alpha_j)}{\prod_j\Gamma(\alpha_j)}\prod_j(\omega_j-\omega_{j+1})^{\alpha_j-1}.
```

**Step 2.** Store `alpha`. [`prior_weightfunction()`](prior_weightfunction.md) fills missing concentrations
from the package option and [`.bias_code()`](dot-bias_code.md) sums the simplex cells.

## What must not change

Use tail sums in local bin order. Reflected bins reuse the same draw.

## Decisions

None recorded

## Checks

* `tests/testthat/test-prior-display.R`
* `tests/testthat/test-nested-weights.R`
