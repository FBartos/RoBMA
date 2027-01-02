<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Log integrand for a pair of arms

Compute the gradient and negative Hessian used to place the quadrature nodes.

| | |
| --- | --- |
| Function | `Pair::evaluate()` in [src/paired.cpp](../../src/paired.cpp) |
| Refers to | [`.pair_log_rows()`](dot-pair_log_rows.md) |
| Referred to by | [`Pair::integrate()`](Pair__integrate.md) |
| Name also occurs in | `.average_line()`, `.average_rest()`, `.cluster_log_average()`, `.selection_error_integral()`, `.z_unit_rank()`, `update.brma()`, `src/jeffreys.h`, `src/mv_postfit.cpp`, `src/pair_profile.h`, `src/paired.cpp`, `src/rm_selection_batch.h`, `src/selection_event.h`, `src/selection_integrals.cpp`, `src/selection_jags.cpp`, `src/selection_types.h` |

## Model and estimand of the local count integrand

Given `mean` $`m`$ and `scale` $`s`$, set $`d=m+sz`$,
$`z\sim N(0,1)`$. For a common midpoint $`x`$ independent of $`z`$,
let $`\eta_j=x+c_j d`$ with $`c_1=1/2,c_2=-1/2`$. Given these,
the two arms have independent binomial or Poisson masses $`f_j`$ as in
[`.pair_log_rows()`](dot-pair_log_rows.md). Evaluate

```math
H=\log p(x)+\log\varphi(z)+\sum_j\log f_j,
```

omitting prior terms for fixed dimensions.

## Derivation

1. For a beta midpoint probability $`p=\mathrm{logit}^{-1}(x)`$,
   $`dp/dx=p(1-p)`$. Thus the log density in $`x`$ is
   $`a\log p+b\log(1-p)-\log B(a,b)`$. Its score and negative
   second derivative are $`a(1-p)-bp`$ and $`(a+b)p(1-p)`$.
   A normal log rate contributes $`-u^2/2-\log(b\sqrt{2\pi})`$
   with $`u=(x-a)/b`$, score $`-u/b`$ and curvature $`1/b^2`$.
   A free deviation contributes $`-(z^2+\log(2\pi))/2`$, score
   $`-z`$ and curvature one.
2. `softplus` evaluates $`S(t)=\log(1+e^t)`$ by factoring out
   $`\exp(\max(0,t))`$. For binomial $`p_j=\mathrm{logit}^{-1}(\eta_j)`$,
   the variable log mass is $`-y_j S(-\eta_j)-(n_j-y_j)S(\eta_j)`$.
   Differentiate to obtain `g` $`=y_j-n_j p_j`$ and `h`
   $`=n_j p_j(1-p_j)`$. For Poisson $`t_j=\eta_j+\log n_j`$
   the term $`y_j t_j-e^{t_j}`$ gives $`g=y_j-e^{t_j}, h=e^{t_j}`$.
3. With $`v=(1,c_js)^\top`$, the chain rule adds $`gv`$ to
   `gx,gz` and $`hvv^\top`$ to `hxx,hxz,hzz` on free coordinates.

## What must not change

`constant` already contains the prior normalizer and the count
constants. Unit curvature on a fixed axis merely pads the solve.

## Decisions

None recorded

## Checks

`maths/checks/sampling-graph.wl` and `tests/testthat/test-maths-sampling-graph.R`
