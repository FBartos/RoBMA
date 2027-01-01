<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The crossed Gaussian likelihood

Integrates study and group effects using matrices in group coordinates.

| | |
| --- | --- |
| Function | `MvGrouped::logDensity()` in [src/selection_jags.cpp](../../src/selection_jags.cpp) |
| Refers to | [`.grouped_graph()`](dot-grouped_graph.md) |
| Referred to by | [`MvTree::logDensity()`](MvTree__logDensity.md) |
| Name also occurs in | `src/mv_postfit.cpp`, `src/selection_jags.cpp` |

## Model and estimand of the crossed Gaussian likelihood

For the two membership matrices $`Z,S`$ of [`.grouped_graph()`](dot-grouped_graph.md), let
$`D=\operatorname{diag}(v_i+w_0)`$, $`A=D+w_1ZZ^\top`$ and
$`C=w_2 I+w_3 R`$. Given the means and variance components,
`drmmv_grouped` returns the log density of $`x\sim N(\mu,A+SCS^\top)`$.

## Derivation

**Step 1.** Since $`Z^\top D^{-1}Z`$ is diagonal with entries `sigma`,
the determinant lemma and inverse update give

```math
\log|A|=\sum_i\log D_{ii}+\sum_k\log(1+w_1\sigma_k),\qquad A^{-1}=D^{-1}-D^{-1}Z\operatorname{diag}(f_k)Z^\top D^{-1},\quad f_k=\frac{w_1}{1+w_1\sigma_k}.
```

**Step 2.** For $`r=x-\mu`$ compute `t_k` from $`Z^\top D^{-1}r`$ and
`c_k` as $`f_k t_k`$. Then $`A^{-1}r=D^{-1}(r-Zc)`$.
Expanding gives `quad_A` $`=(r-Zc)^\top D^{-1}(r-Zc)+c^\top c/w_1`$,
omitting the penalty if $`w_1=0`$. Form `q_g` $`=S^\top A^{-1}r`$
and `P_mat` $`=S^\top A^{-1}S`$ by group sums.

**Step 3.** Factor $`B=C^{-1}+P`$ only for supplied $`R`$, $`w_3>0`$ and
$`\lambda_{\min}(C)>10^{-12}\lambda_{\max}(C)`$.
Write $`C=tU\operatorname{diag}(a+b\lambda_g)U^\top`$ with
`total` $`t=w_2+w_3`$ and shares $`a=w_2/t,b=w_3/t`$, using the supplied eigensystem
of $`R`$. Invert the eigenvalues
and add $`G\log t`$ to `logdet_share`. Completing the square in
the group effects with exponent $`-(u^\top Bu-2q^\top u)/2`$
adds $`\log|C|+\log|B|`$ to `logdet_A` and
subtracts $`q^\top B^{-1}q`$ from `quad_A`.

**Step 4.** Otherwise set $`C=LL^\top`$ using square roots `s_eig`, taking
$`L=\sqrt{w_2}I`$ for absent $`R`$ or $`w_3=0`$. Integrating
standard normals gives $`B=I+L^\top PL`$. The determinant increment
is $`\log|B|`$ and `u_g` is $`L^\top q`$ in the same quadratic.
The Cholesky solve gives `quad_S` as a squared norm.

**Step 5.** For zero `C` both increments vanish. Return
$`-(m\log(2\pi)+\mathrm{logdet\_total}+\mathrm{quad})/2`$.

## What must not change

Keep repeated memberships, the full group correlation and singular
positive semidefinite group laws.

## Decisions

None recorded

## Checks

* `tests/testthat/test-mv-fastpaths.R`
* `tests/testthat/test-phase-ab-regressions.R`
* `maths/checks/native-gaussian.wl`
