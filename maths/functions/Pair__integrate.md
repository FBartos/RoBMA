<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Adaptive integration of the pair

Average over the free coordinates in [`Pair::evaluate()`](Pair__evaluate.md).

| | |
| --- | --- |
| Function | `Pair::integrate()` in [src/paired.cpp](../../src/paired.cpp) |
| Refers to | [`Pair::evaluate()`](Pair__evaluate.md) |
| Referred to by | [`rm_pair_scores()`](rm_pair_scores.md) |
| Name also occurs in | `.beta_product_interval_mass_adaptive()`, `.beta_product_probability()`, `.beta_product_scale_density()`, `.chart_conditioned()`, `.cluster_scalar_denominator()`, `.converted_parts()`, `.derived_curve()`, `.funnel_sources()`, `.integrate_heterogeneity()`, `.law_inv_moment()`, `.multi_split_zero_density()`, `.project_event()`, `.reconstruct_selection()`, `.rotation_over_shares()`, `.rotation_probability()`, `.scalar_probability()`, `.scale_shift_law_prob()`, `.secondary_probability()`, `.selection_frame()`, `.selection_log_piece()`, `.selection_plan()`, `.selection_propriety()`, `.sensitivity()`, `.split_zero_density()`, `.weight_expectation()`, `.z_selection_target()`, `src/mv_postfit.cpp`, `src/paired.cpp`, `src/projection.h`, `src/selection_exchange.h` |

## Model and estimand of the adaptive count score

For the log integrand $`H`$ of the shared midpoint and standard normal
deviation the target is $`\log\int e^{H(u)}\,du`$. A point midpoint
and a zero within SD each remove one axis.

## Derivation

**Step 1.** Near a trial center $`c`$, approximate $`H(c+\delta)`$ by
$`H(c)+g^\top\delta-\delta^\top R^\top R\delta/2`$, with
$`g=\nabla H(c)`$, $`R^\top R=-\nabla^2 H(c)`$. The upper
triangle of $`R`$ is `rx,cross,rz`. Solve
$`R^\top R\delta=g`$ and backtrack until the increase suffices.

**Step 2.** Substitute $`u=c+R^{-1}t`$. Thus `dz` is $`t_z/r_z`$ and
`xi` is $`c_x+(t_x-\mathrm{cross}\,dz)/r_x`$. The log absolute
Jacobian is $`-\log r_x-\log r_z`$, the negative of `log_scale_norm`.

**Step 3.** For product nodes with normal probabilities $`P_j`$, `offset`
contributes $`\log P_j-\log\varphi(t_j)`$ per free axis.
`logsum` accumulates by factoring out the larger exponential, giving

```math
\log\sum_t\exp\left(H(c+R^{-1}t)+\sum_j\mathrm{offset}(t_j)\right)-\log|\det R|.
```

**Step 4.** In the Poisson sum factor $`e^x`$ out of both rates, leaving
`rate_coef` $`=\sum_j n_j e^{c_j d}`$ with arm signs $`c_j=\pm1/2`$.
Accept successive log results differing by less than $`2\,10^{-6}`$,
or signal nonconvergence with a missing value.

## What must not change

Use the actual log integrand at each node. Curvature only sets the grid.
With both axes fixed return the log mass directly.

## Decisions

None recorded

## Checks

`maths/checks/sampling-graph.wl` and `tests/testthat/test-maths-sampling-graph.R`
