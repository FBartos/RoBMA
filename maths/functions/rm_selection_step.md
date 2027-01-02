<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The step-weighted moments and tails

Splits a selected normal row at the limit supplied by [`.selection_step()`](dot-selection_step.md).

| | |
| --- | --- |
| Function | `rm_selection_step()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`.selection_step()`](dot-selection_step.md), [`log_norm_interval()`](log_norm_interval.md) |
| Referred to by | [`.selection_step()`](dot-selection_step.md) |
| Name also occurs in | `.selection_step()`, `src/mv_postfit.cpp`, `src/paired.cpp` |

## Model and estimand of the step-weighted moments and tails

Let $`X=\mu+sU`$, $`s>0`$, $`U\sim N(0,1)`$. Give descending bins
weights $`w_j`$ with $`A=E[w(X)]`$. With `mass_only` return just
$`\log A`$. Otherwise also return mean and variance under $`w\,dP/A`$
and both unnormalized log tail masses at `limit`, or two $`-\infty`$
placeholders if no limit is supplied.

## Derivation

**Step 1.** Standardize descending `edges` to $`a_j`$. The density factor
$`1/s`$ cancels the Jacobian. Bin mass is
$`w_j[\Phi(a_j)-\Phi(a_{j+1})]`$. `log_interval_mass()` differences
probabilities on the log scale as in [`log_norm_interval()`](log_norm_interval.md). `log_add()` combines log masses
$`x,y`$ as $`\max(x,y)+\log(1+\exp(-|x-y|))`$.
Split only the bin crossing `limit` for `lower` and `upper`. Masses above $`10^{-280}`$ do not need the log scale
until their last step (`step_masses()`).

**Step 2.** Integrate $`u\phi=-\phi'`$ and $`u^2\phi=\phi-(u\phi)'`$.
The infinite endpoints vanish. Adjacent bins give

```math
\delta_j=(w_j-w_{j+1})\phi(a_{j+1})/A,\qquad E_w U=\sum_j\delta_j,\qquad E_w U^2=1+\sum_j a_{j+1}\delta_j.
```

**Step 3.** Thus `first` and `second` give $`\mu+s\,\mathrm{first}`$ and
$`s^2(1+\mathrm{second}-\mathrm{first}^2)`$.

## What must not change

At a supplied limit the tails sum to $`A`$ on the probability scale.
[`.selection_step()`](dot-selection_step.md) handles a scalar zero SD as a point mass, but zeros
in an SD vector reach this positive-SD calculation and can lose the atom.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-native-selection.R`
* `maths/checks/native-gaussian.wl`
