<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# A small normal tail

Keeps small opposing tails comparable during mixture inversion.

| | |
| --- | --- |
| Function | `log_norm_tail_neg()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | none |
| Referred to by | [`log_norm_interval()`](log_norm_interval.md) |
| Name also occurs in | `src/mv_postfit.cpp` |

## Model and estimand of a small normal tail

For $`a=-\mathrm{z\_neg}\ge0`$ return an approximation to
$`\log P(Z\le-a)`$ for standard normal $`Z`$.

## Derivation

**Step 1.** Symmetry gives $`\Phi(-a)=\operatorname{erfc}(a/\sqrt2)/2`$.

**Step 2.** For large `a` integrate the upper tail by parts using
$`x\phi(x)=-\phi'(x)`$. For $`I_k=\int_a^\infty x^{-k}\phi(x)\,dx`$,
$`I_k=\phi(a)a^{-k-1}-(k+1)I_{k+2}`$. Three substitutions give

```math
I_0=\frac{\phi(a)}a(1-a^{-2}+3a^{-4})-15I_6.
```

**Step 3.** From 25 onward omit the remainder and take the log using `inv_a2`
and `log1p`, with $`\log\phi(a)=-(a^2+\log(2\pi))/2`$.

## What must not change

The tail series is asymptotic. Do not treat it as an exact identity.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-regressions.R`
