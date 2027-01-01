<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian factor projection of a publication event

Computes the sum of row densities for `.project_part()` and the batched projection.

| | |
| --- | --- |
| Function | `rm::sel::Projection::run()` in [src/projection.h](../../src/projection.h) |
| Refers to | [`.project_event()`](dot-project_event.md) |
| Referred to by | [`.project_event()`](dot-project_event.md) |
| Name also occurs in | `.draw_models()`, `.hypothesis_table()`, `.sampler_details()`, `src/mv_postfit.cpp`, `src/projection.h`, `src/selection_integrals.cpp`, `src/selection_r.cpp` |

## Model and estimand of factor projection

As in [`.project_event()`](dot-project_event.md), let the Gaussian context be
$`C\sim N(m,H)`$. At fixed context the candidate has law $`N(C,I)`$
tilted by the reporting weight $`W`$ divided by $`A(C)=E[W|C]`$.
The target is the sum of the marginal densities of
$`Y_i/\mathrm{se}_i`$ after averaging over contexts. Here the
integrated covariance $`I`$ admits a Gaussian factor representation
with independent residuals given the factors.

## Derivation

**Step 1.** `setup()` factors $`H=RR^\top`$ with up to two active columns.
A context node gives `center` $`c=m+Rx`$. At a common standard
normal node $`t`$, `accumulate()` uses location
$`l_i=c_i+s\,\mathrm{load}_i t`$ and residual SD $`d_i`$.
The direction $`s=\pm1`$ merely reflects the factor. For query
bin $`b`$ define $`B_i(b)=E[W|c,t,Y_i\text{ in bin }b]`$.
Independence of the residuals makes this constant inside the bin.

**Step 2.** With context and factor probability weights $`p_x,p_t`$, the
contribution to row $`i`$ at grid point $`z`$ is

```math
\frac{p_xp_t}{A(c)}\frac{\mathrm{se}_i}{d_i}\phi\left(\frac{\mathrm{se}_i z-l_i}{d_i}\right)B_i(b).
```

The SE is the Jacobian. `normalizer` is the log mass integrated over
factors at this context. For product selection let $`P_j`$ be the
row's conditional mean weight (`portions` stores logs). Then
$`B_i(b)=w_i(b)\prod_{j\ne i}P_j`$, taking exempt weights as one.

**Step 3.** For best selection `best_weights()` starts with unit mass on an empty
rank worse than all others. For each eligible sibling with bin
probabilities $`p_{jb}`$, update the mass of the best rank by

```math
q'_{h}=\sum_{k,b:\min(k,r_b)=h}q_k p_{jb}.
```

Average the weight at the minimum of the final rank and the query
rank. An exempt query has empty rank and an empty event weighs one.

**Step 4.** For nested products `setup_nested()` checks that off-diagonals divided
by the two row units are a common variance plus a group excess for
siblings. The remaining diagonal gives the residual variance. Replace
the factor shift by $`s u_i(a t_0+b_g t_g)`$. At each parent node
`accumulate_nested()` first forms `log_pg` for

```math
P_g(t_0)=\sum_{t_g}p_{t_g}\prod_{j\in g}P_j(t_0,t_g).
```

For row $`i\in g`$, multiply other groups' masses by the within-group
sibling product and sum step 2 over its own group and parent nodes.

**Step 5.** For tabulated products `deposit_log()` includes $`1/\sqrt{2\pi}`$
in `log_scale_w` and defers the query weight. Approximate a kernel
centered a fraction $`f`$ along a grid interval of width 0.05 in
residual SDs by cubic interpolation. At offsets
$`k\in\{-1,0,1,2\}`$ deposit the coefficient
$`\prod_{j\ne k}(f-j)/(k-j)`$ times its scale. Large scales or
centers outside the stencil use direct evaluation. `convolve_into()`
sums Gaussian exponentials, discards negative interpolation artifacts
and applies the query weight.

**Step 6.** Refine Hermite rules, checking integrated weight against $`A(c)`$,
resolution relative to residual SD and changes relative to each row's
peak. Product projection skips context nodes whose probability mass
is below $`10^{-6}`$ times the working tolerance. The table method
also omits small deposits and Gaussian tail terms. Sum the resolved
rows. Otherwise request general conditioning.

## What must not change

Normalize at each retained context. Keep the queried row in the denominator
and all eligible competitors in the numerator. Refinement bounds neither
interpolation error nor the total omitted contribution.

## Decisions

None recorded

## Checks

`tests/testthat/test-phase-ab-regressions.R`, `tests/testthat/test-zplot.R` and `tests/testthat/test-maths-reconstruction.R`.
