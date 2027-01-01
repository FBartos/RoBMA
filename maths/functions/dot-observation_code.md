<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Independent and conditionally independent selected normals

Writes Gaussian observations for independent estimates or retained cluster intercepts.

| | |
| --- | --- |
| Function | `.observation_code()` in [R/bias.R](../../R/bias.R) |
| Refers to | none |
| Referred to by | [`.bias_code()`](dot-bias_code.md), [`.compile()`](dot-compile.md), [`.selection_graph()`](dot-selection_graph.md), [`.selection_plan()`](dot-selection_plan.md), [`UniSelected::logDensity()`](UniSelected__logDensity.md), [`prior_PEESE()`](prior_PEESE.md), [`prior_PET()`](prior_PET.md) |
| Name also occurs in | `.compile()` |

## Model and estimand of the scalar observation likelihood

For row $`i`$ let $`s_i`$ be its sampling SE and $`\tau_i`$ its
heterogeneity SD. In a cluster let $`\gamma_g\sim N(0,1)`$ independently
and let $`\rho`$ be the between-cluster variance share. Set $`\rho=0`$
for independent estimates. With direction $`d`$ and eligibility $`e_i`$,

```math
m_i=\eta_i+\tau_i\sqrt{\rho}\gamma_{g(i)}+d e_i(\beta_{\rm PET}s_i+\beta_{\rm PEESE}s_i^2),\qquad v_i=s_i^2+(1-\rho)\tau_i^2.
```

Given retained effects, candidates are independent $`N(m_i,v_i)`$.
Let $`h_i(y)`$ be the active relative weight of the signed outcome
or one for exempt rows. The likelihood with case powers $`a_i`$ is

```math
\prod_i\left[\frac{\varphi((y_i-m_i)/\sqrt{v_i})\,h_i(y_i)}{\sqrt{v_i}\,E[h_i(Y_i)]}\right]^{a_i}.
```

## Derivation

**Step 1.** Add the gated slope terms to `linear` to form `obsMean`.
`prec` is $`1/v_i`$. With no active partition the unpowered
density uses `dnorm`.

**Step 2.** Orient both data and mean by $`d`$ (absolute Jacobian one).
For exempt rows $`h_i(y)=E[h_i(Y_i)]=1`$. For eligible rows
`drmunisel` uses `region` for the numerator and descending cuts
$`c_j`$ with infinite outer endpoints for the denominator

```math
E[h_i(Y_i)]=\sum_j w_j\left[\Phi((s_i c_{j-1}-d m_i)/\sqrt{v_i})-\Phi((s_i c_j-d m_i)/\sqrt{v_i})\right].
```

**Step 3.** `selPower` multiplies the entire normalized log density.
Grouping nodes by cluster changes only indexing. For scattered
rows use `rowsC` indices for both means and precisions.

## What must not change

The shared cluster effect stays outside each row normalizer. Use the sampling SE for selection. Ordinary powered Gaussian rows have a separate graph in the caller.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-target.R`
* `tests/testthat/test-maths-selection.R`
* `tests/testthat/test-maths-selection-graph.R`
