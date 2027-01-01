<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Information from independent clusters

Evaluates the trace using one pass through the rows and one through the groups.

| | |
| --- | --- |
| Function | `jeffreys::clustered()` in [src/jeffreys.h](../../src/jeffreys.h) |
| Refers to | [`jeffreys::log_density()`](jeffreys__log_density.md) |
| Referred to by | [`.jeffreys_code()`](dot-jeffreys_code.md), [`JeffreysClustered::logDensity()`](JeffreysClustered__logDensity.md), [`rm_jeffreys()`](rm_jeffreys.md) |
| Name also occurs in | `.declare_samplers()`, `.option_value()`, `.sampler_groups()`, `src/jeffreys.h`, `src/mv_postfit.cpp`, `src/selection_jags.cpp` |

## Model and estimand of the clustered Jeffreys trace

Within a group let $`y \sim N(X\beta,M)`$, with sampling covariance
$`V=\mathrm{diag}(v_i)`$, squared relative SDs `a` and between share
$`\rho`$ (`share`). For SD `t` the random covariance is

```math
T=\mathrm{diag}(t^2(1-\rho)a_i)+ll^\top,\qquad l_i=t\sqrt{\rho a_i},\qquad M=V+T.
```

Sum $`\mathrm{tr}[(M^{-1}T)^2]`$ over independent groups for [`jeffreys::log_density()`](jeffreys__log_density.md).

## Derivation

**Step 1.** At zero share the diagonal ratios `w` are $`t^2a_i/(v_i+t^2a_i)`$.
Otherwise put $`D=M-ll^\top`$, $`u=D^{-1}l`$, $`d=1+l^\top u`$
(`1 + q[g]`). Multiplication verifies $`M^{-1}=D^{-1}-uu^\top/d`$.

**Step 2.** Write $`M^{-1}T=I-M^{-1}V=W+uu^\top V/d`$, where
$`W_{ii}=1-v_i/D_{ii}`$ (`w`) and $`W`$ is diagonal.
`uz` is $`u_i^2 v_i`$ before division by `d`.

**Step 3.** Taking the trace of the square gives

```math
\sum_i W_{ii}^2 + 2(u^\top VWu)/d + (u^\top Vu)^2/d^2.
```

The last two numerators use `cross[g]` and `square[g]` respectively.

## What must not change

Square the group sum in the last term. At unit share only this term remains.

## Decisions

None recorded

## Checks

`maths/checks/jeffreys.wl` and `tests/testthat/test-maths-declared-priors.R`.
