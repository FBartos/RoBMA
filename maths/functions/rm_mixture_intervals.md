<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Equal-mass predictive intervals

Inverts the predictive distribution used in pooled summaries.

| | |
| --- | --- |
| Function | `rm_mixture_intervals()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`.mixture_intervals()`](dot-mixture_intervals.md) |
| Referred to by | none |
| Name also occurs in | `.mixture_intervals()`, `src/mv_postfit.cpp`, `src/paired.cpp` |

## Model and estimand of equal-mass predictive intervals

In each column of [`.mixture_intervals()`](dot-mixture_intervals.md) choose one of `n` draws uniformly
and set $`Y=m_i+t_i Z`$, $`Z\sim N(0,1)`$. Return the first value at
which the CDF reaches $`p`$ for $`0<p<1`$, with support limits at the endpoints.

## Derivation

**Step 1.** Write $`z_i=(x-m_i)/t_i`$ for positive scales. Then

```math
nF(x)=\sum_{t_i>0}\Phi(z_i)+\sum_{t_i=0}1\{m_i\le x\}.
```

With only atoms return sorted position $`\lceil np\rceil`$, testing
empirical fractions directly for equality.

**Step 2.** Below the smallest component quantile no component reaches the target.
At the largest all do. Use these extrema of `q_buf` to bracket the root.

**Step 3.** For nonnegative `z` count one minus the upper tail. `n_above`
counts these normal components and `n_pt_le` the included atoms.
The residual is
`err` $`=n_{\rm above}+n_{\rm pt,le}-np+\mathrm{tail\_lo}-\mathrm{tail\_hi}`$.
The first pass neglects tails at and beyond ten SDs.
When integer counts balance and tails are tiny, compare their log sums.

**Step 4.** Between jumps `sum_pdf` is $`\sum_{t_i>0}\phi(z_i)/t_i`$.
Use the Newton step within the bracket or bisect, moving `right`
leftward whenever the CDF reaches the target. Return that upper endpoint.

## What must not change

Keep atom multiplicities and the first crossing. Output transformations
belong to the caller.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-prediction.R`
* `tests/testthat/test-phase-ab-regressions.R`
