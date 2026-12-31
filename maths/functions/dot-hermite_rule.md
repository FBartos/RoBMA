<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Standard normal integration nodes and log offsets

Used by [`.pair_marginal()`](dot-pair_marginal.md) and [`.new_cluster_scores()`](dot-new_cluster_scores.md).

| | |
| --- | --- |
| Function | `.hermite_rule()` in [R/paired.R](../../R/paired.R) |
| Refers to | [`.new_cluster_scores()`](dot-new_cluster_scores.md), [`.pair_marginal()`](dot-pair_marginal.md) |
| Referred to by | [`.new_cluster_scores()`](dot-new_cluster_scores.md), [`.pair_marginal()`](dot-pair_marginal.md) |
| Name also occurs in | `.projection_rule()` |

## Model and estimand of Gaussian quadrature

For $`Z\sim N(0,1)`$ with density $`\varphi`$, choose nodes and probabilities
integrating $`E[f(Z)]`$ exactly through polynomial degree $`2n-1`$.
For Lebesgue integrals the required weights are $`w_j/\varphi(x_j)`$.

## Derivation

**Step 1.** The orthonormal probabilists' Hermite polynomials have $`p_0=1`$, $`p_1=x`$ and

```math
\sqrt{i}p_i=xp_{i-1}-\sqrt{i-1}p_{i-2}.
```

Thus the zeros `x` of $`p_n`$ are the eigenvalues of `J+t(J)`.

**Step 2.** At a zero the eigenvector consists of the first $`n`$ polynomials.
Its squared normalized first component gives the probability. Telescoping
the differentiated recurrence and using $`p'_n=\sqrt n p_{n-1}`$ gives

```math
w_j^{-1}=\sum_{i=0}^{n-1}p_i(x_j)^2=n p_{n-1}(x_j)^2.
```

**Step 3.** `b` ends at $`p_{n-1}`$. Add $`(\log(2\pi)+x_j^2)/2`$ to `log_weight`.

## What must not change

The tables in `src/hermite.h` store probabilities before this correction.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-likelihood.R`
