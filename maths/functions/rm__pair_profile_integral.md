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

**Step 1.** If $`l`$ is log concave, so is the integrand. Find its mode $`m`$ by Newton steps inside
a bracket of the root of the derivative and set $`v^{-2}=u^{-2}-l''(m)`$.

**Step 2.** Substitute $`d=m+vt`$. With normal probabilities $`P_k`$ at the
nodes $`t_k`$ the integral is

```math
\frac{v}{u}\sum_kP_k\exp\left[l(m+vt_k)+\frac{t_k^2}{2}-\frac{(m+vt_k-c)^2}{2u^2}\right].
```

**Step 3.** Larger rules follow while successive values differ. At $`u=0`$ return $`l(c)`$.

**Step 4.** A midpoint prior with polynomial tails makes $`l`$ not log concave, and the
integrand can have one mode near $`c`$ and one near the maximum of $`l`$. Then, and if the rules
of step 3 still differ, `pair_profile_panels()` integrates between the knots. In each panel, no wider than
$`(u^{-2}+|l''|)^{-1/2}`$ (up to 100,001 panels per interval), it uses eight Gauss-Legendre nodes. It
covers $`c`$ and the maximum of $`l`$ with $`10u`$ on both sides, outside of which both factors
decline, but not more than $`u\sqrt{2(l_{\max}-e+45)}`$ around $`c`$, where $`e`$ is the largest
exponent at $`c`$ and the knots. Beyond this the integrand is below $`e^{-45}`$ of its maximum.
An interval is skipped if the larger value of $`l`$ at its ends and the normal exponent at its
point nearest to $`c`$ add up to less than $`e-60`$.

## What must not change

The result is the unpowered likelihood of one repetition.

## Decisions

`2026-12-31-weights-repeat-estimate-effects`

## Checks

`tests/testthat/test-count-weights.R`
