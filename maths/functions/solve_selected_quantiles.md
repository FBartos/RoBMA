<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The selected mixture inverse

Inverts a piecewise weighted Gaussian mixture with jumps and gaps in its support.

| | |
| --- | --- |
| Function | `solve_selected_quantiles()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | none |
| Referred to by | [`rm_selected_chart_quantiles()`](rm_selected_chart_quantiles.md), [`rm_selected_mixture_quantiles()`](rm_selected_mixture_quantiles.md) |
| Name also occurs in | `src/mv_postfit.cpp` |

## Model and estimand of the selected mixture inverse

For increasing limits $`b_j`$, let component $`i`$ have normal CDF
$`H_i`$, density $`f_i`$ and adjusted coefficients $`a_{ij}`$
including its mixture mass. Add atoms of mass $`v_k`$ at $`x_k`$.
For the resulting unit-mass law return $`\inf\{x:F(x)\ge q\}`$.

## Derivation

**Step 1.** In bin $`j`$, `prefix[j]` holds all earlier continuous mass.
At or below `x`, `pts_le` sums atom masses and `n_pts_le` counts atoms.

```math
F(x)=\sum_{x_k\le x}v_k+\mathrm{prefix}_j+\sum_i a_{ij}[H_i(x)-H_i(b_j)].
```

**Step 2.** `pdf` is $`\sum_i a_{ij}\phi((x-\mu_i)/s_i)/s_i`$ away from
boundaries. Use a bracketed Newton step or bisect, retaining equality
on the upper side. A zero-weight bin has constant continuous CDF.
There compare the mass below and above in the ratio $`q:(1-q)`$,
treating a discrepancy within `plateau_eps` as equality.

**Step 3.** Near cancellation partition components and atoms by location at `x`.
For total masses $`L,R`$ on the two sides the residual is

```math
F(x)-q=(1-q)L-qR+\sum_{\mu_i>x}F_i(x)-\sum_{\mu_i\le x}S_i(x),
```

where $`F_i,S_i`$ include the adjusted component masses. Accumulate
small tails directly. An exact tie in equal-mass counts cancels the
bulk term $`(1-q)L-qR`$. When its magnitude is within `bulk_tol` and
both tails are at most $`10^{-12}`$, compare only the log tail sums.

**Step 4.** Process increasing probabilities, carrying the lower bound forward.
Return the upper endpoint or the first atom in the final bracket.

## What must not change

A plateau requires its left edge. Keep jumps and weight each normal
within its own bins before inversion.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-regressions.R`
* `tests/testthat/test-maths-prediction.R`
