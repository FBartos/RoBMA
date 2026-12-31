<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Additional repetitions of a pair of counts

[`.count_graph()`](dot-count_graph.md) adds this `drmpairs` factor for each pair with a weight other than one.

| | |
| --- | --- |
| Function | `PairRepetitions::logDensity()` in [src/selection_jags.cpp](../../src/selection_jags.cpp) |
| Refers to | [`.count_graph()`](dot-count_graph.md), [`.pair_log_rows()`](dot-pair_log_rows.md), [`.pair_profile()`](dot-pair_profile.md), [`rm::pair_profile_integral()`](rm__pair_profile_integral.md) |
| Referred to by | none |
| Name also occurs in | `src/mv_postfit.cpp`, `src/selection_jags.cpp` |

## Model and estimand of the additional repetitions

Let $`f_1f_2`$ be the two arm masses given the midpoint $`M`$ and the
log ratio $`D`$, as in [`.pair_log_rows()`](dot-pair_log_rows.md). Each repetition has its own
$`M`$ and its own $`D\sim N(c,u^2)`$, and all share the mean `p[0]`,
which includes the cluster effect, and the within SD `p[1]`. With
$`e=w-1`$ additional repetitions (`p[2]`) return

```math
e\log E_{M,D}[f_1f_2].
```

## Derivation

**Step 1.** The graph keeps one repetition with sampled $`(M,D)`$. Integrating
it gives $`E[f_1f_2]`$, so with this factor the row contributes
$`E[f_1f_2]^w`$ to the posterior of the shared parameters. Given
these, the sampled pair has the posterior of one repetition.

**Step 2.** $`l(d)=\log E_M[f_1f_2\mid D=d]`$ depends on the data and the
midpoint prior only. `p[3]` holds its knots, values and slopes from
[`.pair_profile()`](dot-pair_profile.md), so each update needs

```math
\log\int\exp[l(d)]\,N(d;c,u^2)\,dd.
```

[`pair_profile_integral()`](rm__pair_profile_integral.md) returns it.

## What must not change

The exponent applies after both integrals. It is negative for weights
below one, where the total exponent $`w`$ is still positive.

## Decisions

`2026-12-31-weights-repeat-estimate-effects`

## Checks

`tests/testthat/test-count-weights.R`
