<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Selected estimate averaged over its estimate-level effect

Used by `drmselrepeat` and [`.selection_repetitions()`](dot-selection_repetitions.md).

| | |
| --- | --- |
| Function | `rm::selected_repetition()` in [src/selection_repeat.h](../../src/selection_repeat.h) |
| Refers to | [`.selection_repetitions()`](dot-selection_repetitions.md), [`rm::sel::eval_active_row()`](rm__sel__eval_active_row.md) |
| Referred to by | [`.selection_repetitions()`](dot-selection_repetitions.md), [`SelectedRepetitions::logDensity()`](SelectedRepetitions__logDensity.md) |
| Name also occurs in | `src/selection_jags.cpp`, `src/selection_r.cpp`, `src/selection_repeat.h` |

## Model and estimand of one integrated repetition

In signed coordinates let $`T\sim N(m,h)`$ be the true effect of the estimate and
$`X\mid T\sim N(T,v)`$ its candidate outcome. Publication conditions on $`T`$, so the density
of the published $`x`$ is $`\varphi_v(x-T)w(x)/A(T)`$ with $`A(T)=E[w(X)\mid T]`$ from
[`eval_active_row()`](rm__sel__eval_active_row.md). Return

```math
\log\int\frac{\varphi_v(x-t)w(x)}{A(t)}\varphi_h(t-m)\,dt.
```

## Derivation

**Step 1.** Let $`S=h+v`$. The two normal densities factor into $`\varphi_S(x-m)`$ and the law of $`T`$ given
$`x`$ before selection, with mean $`c=m+h(x-m)/S`$ and variance $`r^2=hv/S`$. Hence the target is

```math
\log\varphi_S(x-m)+\log w(x)+\log E_{T\sim N(c,r^2)}[1/A(T)].
```

Exempt rows and constant weights have $`A=w`$, and the last two terms cancel.

**Step 2.** $`(\log A)''=[\operatorname{Var}(X\mid T,\text{published})/v-1]/v\ge-1/v`$. With $`T=c+rz`$ the log integrand
$`-z^2/2-\log A(c+rz)`$ has second derivative at most $`-1+r^2/v=-v/S<0`$, so it is log concave.

**Step 3.** The trapezoidal rule with step 1/4 sums outward from the largest of unit steps from $`z=0`$. By log concavity the terms decline
geometrically once they decline, which bounds the omitted tail by that of the last ratio.

## What must not change

The average is of $`1/A`$, not of $`A`$. Publication conditions on the estimate-level effect. Thresholds use the
sampling SE.

## Decisions

`2026-12-31-weights-repeat-estimate-effects`

## Checks

`tests/testthat/test-selection-weights.R`
