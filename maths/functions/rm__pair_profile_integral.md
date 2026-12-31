<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Normal average of a pair likelihood profile

Integrates the estimate-level effect for `drmpairs` and [`.pair_log_rows()`](dot-pair_log_rows.md).

| | |
| --- | --- |
| Function | `rm::pair_profile_integral()` in [src/pair_profile.h](../../src/pair_profile.h) |
| Refers to | [`.pair_log_rows()`](dot-pair_log_rows.md), [`.pair_profile()`](dot-pair_profile.md) |
| Referred to by | [`.pair_log_rows()`](dot-pair_log_rows.md), [`PairRepetitions::logDensity()`](PairRepetitions__logDensity.md) |
| Name also occurs in | `src/pair_profile.h`, `src/paired.cpp`, `src/selection_jags.cpp` |

## Model and estimand of the profile average

For the profile $`l`$ of [`.pair_profile()`](dot-pair_profile.md), mean $`c`$ and SD $`u`$ return

```math
\log\int\exp[l(d)]\,N(d;c,u^2)\,dd.
```

## Derivation

**Step 1.** The integrand is log concave if the midpoint prior is. Find its mode $`m`$ by Newton steps inside
a bracket of the root of the derivative and set $`v^{-2}=u^{-2}-l''(m)`$.

**Step 2.** Substitute $`d=m+vt`$. With normal probabilities $`P_k`$ at the
nodes $`t_k`$ the integral is

```math
\frac{v}{u}\sum_kP_k\exp\left[l(m+vt_k)+\frac{t_k^2}{2}-\frac{(m+vt_k-c)^2}{2u^2}\right].
```

**Step 3.** Larger rules follow while successive values differ. At $`u=0`$ return $`l(c)`$.

## What must not change

The result is the unpowered likelihood of one repetition.

## Decisions

`2026-12-31-weights-repeat-estimate-effects`

## Checks

`tests/testthat/test-count-weights.R`
