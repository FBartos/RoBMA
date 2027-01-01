<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian random blocks in the observation graph

Generates conditional and partly marginalized likelihoods for multivariate
fits with explicit sampling or monitoring requests.

| | |
| --- | --- |
| Function | `.random_graph()` in [R/random-graph.R](../../R/random-graph.R) |
| Refers to | none |
| Referred to by | [`.compile()`](dot-compile.md), [`Project::evaluate()`](Project__evaluate.md) |
| Name also occurs in | `.compile()`, `.fit_request()` |

## Model and estimand of random coefficients and their contribution

Given global parameters, stack each block's coefficients by group,
then by column. Independent blocks have $`U_j\sim N(0,K_j\otimes C_j)`$,
where `K` is group covariance and `C` includes the coefficient shape
and any variance share. Write $`g_j(i)`$ for group membership,
$`Z_{ji}`$ for a design row and $`d_{ji}`$ for its root SD predictor.
Conditional on these coefficients, $`Y\sim N(m,V)`$ with

```math
m_i=X_i c+o_i+\sum_j d_{ji}Z_{ji} U_{j,g_j(i)}.
```

Here $`c`$ includes prior multipliers and $`o_i`$ is the signed eligible
PET or PEESE shift. The marginal covariance adds, for each block,

```math
M^{(j)}_{il}=d_{ji}d_{jl}K_{j,g_j(i),g_j(l)} Z_{ji} C_j Z_{jl}^\top.
```

Monitored coefficients are deviations at the root intercept $`t_j`$.

## Derivation

**Step 1.** `.random_backend()` can integrate unmonitored one-to-one diagonal
intercepts. For these `marg_blocks`, add $`M^{(j)}`$ to `V`.
Use reciprocal variances for independent outcomes, or the Cholesky
factor of each dependency block. For residual $`r`$ in a block of
length $`n`$ and covariance $`LL^\top`$, the log contribution is

```math
-\tfrac12[n\log(2\pi)+2\sum_i\log L_{ii}+\|L^{-1}r\|^2].
```

**Step 2.** In noncentered blocks `Raw` is standard normal. `Unit` is its
image under a factor of $`K\otimes C`$. With diagonal `K` this
factors by group, multiplying the coefficient factor by $`\sqrt{K_{gg}}`$.
This construction also represents zero variance.

**Step 3.** For centered blocks sample `B` with mean `Mean` $`a`$ and covariance
$`t^2(K\otimes C)`$ using the inverse as precision. Then
`Unit` is $`(B-a)/t`$. For $`q`$ coordinates the density of `B` is
$`t^{-q}p_U((B-a)/t)`$, already normalized by the Gaussian node.
This requires positive scale and nonsingular covariance. For independent
SDs `.random_backend()` checks only the first, so a later zero can
cause the covariance inversion to fail in JAGS.
`.centered_starts()` requests `BayesTools::bt_quantile()` at
probability $`1/2`$ for directly sampled ungated SD laws.

**Step 4.** Ordinary centering uses $`a=0`$. Mean centering can move a fixed
term into the mean by solving $`X_T=ZA+E`$ with QR. Repeating
$`a=A c_T`$ across groups gives, for constant spread $`t`$,

```math
X_T c_T+t ZU=E c_T+ZB.
```

`residual_X` keeps $`E`$. A group-constant term can instead enter
the intercept at its group value. A nested child can absorb the
corresponding parent's `B` through the same design map. Resolve
parents first and omit directly absorbed contributions once.

**Step 5.** Where direct absorption is unavailable, including varying SDs,
keep the original predictor and use `spread` times `Unit`,
subtracting the translated mean before scaling. `sampledMean`
adds the bias shift once. Coefficient monitors return $`tU`$ in
either chart. Latent monitors return `B` for centered blocks and
`Raw` for noncentered blocks.

## What must not change

The group covariance and coefficient covariance act on different axes.
Keep the fitted predictor invariant under translation. The marginal
bridge integrates these random effects even when the graph samples them.

## Decisions

None recorded

## Checks

* `tests/testthat/test-random-backend.R`
* `tests/testthat/test-milestone3-compat.R`
* `tests/testthat/test-phase-ab-regressions.R`
