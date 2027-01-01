<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Quantiles of a predictive mixture

Inverts each predictive column for pooled summaries and interval displays.

| | |
| --- | --- |
| Function | `.mixture_intervals()` in [R/estimates.R](../../R/estimates.R) |
| Refers to | none |
| Referred to by | [`.chart_quantile()`](dot-chart_quantile.md), [`pooled_effect.brma()`](pooled_effect.brma.md), [`rm_mixture_intervals()`](rm_mixture_intervals.md), [`summary.marginal_means.brma()`](summary.marginal_means.brma.md) |
| Name also occurs in | `.chart_quantile()`, `summary.brma_samples()`, `summary.marginal_means.brma()` |

## Model and estimand of predictive quantiles

Draw $`d`$ has probability $`1/D`$ and predicts $`Y=m_d+t_d Z`$,
$`Z\sim N(0,1)`$, with $`t_d\ge0`$. For $`0<p<1`$ return
$`Q(p)=\inf\{x:\Pr(Y\le x)\ge p\}`$. Endpoints are support limits.

## Derivation

**Step 1.** Standardize each positive-scale component. A zero scale gives one jump.

```math
F(x)=D^{-1}\left[\sum_{t_d>0}\Phi((x-m_d)/t_d)+\sum_{t_d=0}1\{m_d\le x\}\right].
```

**Step 2.** Below the smallest component quantile every CDF is below $`p`$. At the
largest all reach $`p`$. `C_rm_mixture_intervals` brackets the inverse
with these extremes of `location` plus `scale` times $`\Phi^{-1}(p)`$.
Between jumps its derivative is $`D^{-1}\sum_{t_d>0}\phi((x-m_d)/t_d)/t_d`$.
With atoms only, take sorted position $`\lceil Dp\rceil`$.

**Step 3.** Transform quantiles without a Jacobian or truncation. Conversion
from `COR` requires each quantile in $`(-1,1)`$, excluding infinite
limits. Otherwise `EXP` maps those limits to zero and infinity,
and conversion to `COR` maps them to $`-1`$ and $`1`$.

## What must not change

Keep ties and jumps. The average of component quantiles need not invert the CDF.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-prediction.R`
* `tests/testthat/test-estimates.R`
