<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Normal scores with one shared sampling error

`.rank_one_graph()` fits the joint law. [`.mv_terms()`](dot-mv_terms.md) uses its joint
log density or its estimate deletion moments.

| | |
| --- | --- |
| Function | `.rank_one_terms()` in [R/rank-one.R](../../R/rank-one.R) |
| Refers to | [`.mv_terms()`](dot-mv_terms.md) |
| Referred to by | [`.gls_geometry()`](dot-gls_geometry.md), [`.mv_terms()`](dot-mv_terms.md) |
| Name also occurs in | `.mv_terms()` |

## Model and estimand of a shared sampling factor

At fixed parameters let $`r_i=y_i-m_i=b_i Z+e_i`$ with independent
$`Z\sim N(0,1)`$ and $`e_i\sim N(0,d_i)`$. Here `loading` is $`b`$,
`location` is $`m`$, and `noise` is $`d_i=V_{ii}-b_i^2+K_{ii}\tau_i^2`$.
`.rank_one_plan()` requires diagonal $`K`$ and an exact sampling
decomposition, including constant $`V`$ with no diagonal remainder.
The targets are $`\log p(y)`$ and the mean and variance of $`Y_i\mid y_{-i}`$.

## Derivation

**Step 1.** Completing the square for rows $`A`$ gives $`Z\mid y_A\sim N(c,1/q)`$,

```math
q=1+\sum_{i\in A} b_i^2/d_i,\qquad c=q^{-1}\sum_{i\in A} b_i r_i/d_i.
```

The graph starts with `information` $`q=1`$ and `total` $`qc=0`$.
Each next row has mean $`m_i+b_i c`$ and variance $`d_i+b_i^2/q`$.
Updating both sums after scoring gives the joint density by the chain rule.

**Step 2.** Using all rows instead, integrating the completed square contributes
$`q^{-1/2}`$. With `center` $`c`$ and `error` $`u=r-bc`$, the log density is

```math
-\tfrac12\left[\sum_i\{\log(2\pi d_i)+u_i^2/d_i\}+\log q+c^2\right].
```

**Step 3.** Expanding the quadratic gives precision $`P=D^{-1}-aa^\top/q`$ for
$`D=\mathrm{diag}(d)`$ and `scaled` $`a=D^{-1}b`$. Completing the square
in row $`i`$ gives `variance` $`v_i=1/P_{ii}`$ and conditional mean
$`y_i-v_i(Pr)_i=y_i-v_i u_i/d_i`$.

## What must not change

Preserve loading signs, positive diagonal noise and joint normalization.
The product of all leave-one-out conditionals is generally different.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-likelihood.R`
* `tests/testthat/test-model-resolution.R`
* `maths/checks/shared-factor.wl`
