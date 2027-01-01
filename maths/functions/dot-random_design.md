<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Random coefficient and index designs

Constructs the row design used to project a coefficient covariance into observation space.

| | |
| --- | --- |
| Function | `.random_design()` in [R/variance.R](../../R/variance.R) |
| Refers to | none |
| Referred to by | [`.kernel_plan()`](dot-kernel_plan.md), [`.mv_plan()`](dot-mv_plan.md) |
| Name also occurs in | `.kernel_plan()`, `.mv_plan()` |

## Model and estimand of the within-block covariance

At unit block scale, row $`i`$ contributes $`z_i^\top b_{g_i}`$
with centered Gaussian coefficients and
$`\mathrm{Cov}(b_{g_i},b_{g_j})=H_{ij}DCD`$, where `kernel`
is $`H`$, `D` holds relative SDs and `C` is a correlation matrix.
The target is $`H_{ij}z_i^\top DCD z_j`$.

## Derivation

1. For coefficient formulas pass the formula, data, standardization,
   parsing mode and resolved contrasts to `BayesTools::bt_design()`.
   Use its fitted matrix `Z`. ID has a common SD, diagonal has
   separate SDs and US permits unrestricted correlation.
2. For index formulas set `Z` to level indicators. CS and HCS
   have common off-diagonal correlation $`\rho`$ across cells.
   AR and HAR use $`\rho^{|j-k|}`$ in level order. CAR uses
   $`\rho^{|x_j-x_k|}`$ at numeric positions `index`.
   HCS and HAR allow distinct SDs.
3. For $`K`$ heterogeneous SD units sharing a scale, assign share
   $`w_j`$ to unit $`j`$. With no explicit split or with
   `mean_variance`, $`D_{jj}=\sqrt{K w_j}`$ keeps the mean variance
   at one. With `total_variance` use $`\sqrt{w_j}`$ so the variances
   sum to one. Count the columns of a unit once. Splits across blocks
   always allocate total variance.
4. `BayesTools::bt_covariance()` expands the resulting kernel.
   For ordinary US blocks the default is LKJ(1). The columns
   of a centered factor share an SD and have zero mutual
   correlations for each combination of the other predictors. Scalar defaults are uniform
   on the admissible raw interval.

## What must not change

Index cells select coefficients directly. A contrast design changes
the covariance. A shared factor unit receives just one allocation.

## Decisions

None recorded

## Checks

`tests/testthat/test-explicit-sd.R` and `tests/testthat/test-component-scale.R`.
