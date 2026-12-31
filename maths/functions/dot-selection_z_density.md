<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Selected predictive z curves at three conditioning depths

Computes the fitted curve for [`.z_slices()`](dot-z_slices.md) in joint selection models.

| | |
| --- | --- |
| Function | `.selection_z_density()` in [R/selection-projection.R](../../R/selection-projection.R) |
| Refers to | [`.bias_shift()`](dot-bias_shift.md), [`.project_event()`](dot-project_event.md), [`.selection_frame()`](dot-selection_frame.md), [`.z_slices()`](dot-z_slices.md) |
| Referred to by | [`.project_event()`](dot-project_event.md), [`.z_slices()`](dot-z_slices.md) |
| Name also occurs in | `.z_slices()` |

## Model and estimand of the fitted z curve

At each parameter draw the target for $`k`$ estimates is the
equal-weight density of a fresh reported z score at the requested depth:

```math
f(z)=k^{-1}\sum_{i=1}^k f_{\tilde Y_i/\mathrm{se}_i}(z).
```

Use a new population at marginal depth, the fitted shared effect and
fresh within-cluster variation at cluster depth, and the fitted truth
with its conditional uncertainty at estimate depth. Replicate with
the original sampling covariance $`V`$. Given a context with covariance
$`H`$, normalize the reporting event over integrated variation
$`I`$ as in [`.project_event()`](dot-project_event.md) before averaging contexts.

## Derivation

**Step 1.** Multiply `BayesTools::bt_contributions()` for `a$model` and `draws`
by the transposed design and apply [`.bias_shift()`](dot-bias_shift.md). At marginal
depth [`.selection_frame()`](dot-selection_frame.md) supplies retained random covariance for
`H` and integrated covariance for `I`. Add $`V`$ to `H` if sampling
is conditioned. Otherwise `I` already includes it.

**Step 2.** For fitted effects with Gaussian covariance $`C`$ and independent
observation remainder $`N`$, let $`r`$ be the observed residual
after retained shifts. Regress the effect on their sum. The gain
`K_gain` is $`K=C(C+N)^{-1}`$. The shift is $`Kr`$ and
subtracting the projection leaves covariance

```math
H_*=(\mathrm{Id}-K)C(\mathrm{Id}-K)^\top+KNK^\top.
```

At fixed observed outcomes the publication multiplier is constant
in this allocation. If $`N=0`$ the residual identifies the effect.

**Step 3.** At estimate depth with integrated sampling take $`C=G`$, the
integrated effect covariance. For unit powers $`N=V`$. For an
independently powered row the fitted Gaussian kernel gives
$`N_{ii}=V_{ii}/w_i`$ by multiplying its quadratic by $`w_i`$.
Replication uses $`H=H_*`$ and $`I=V`$. With retained sampling the truth is
$`y-e`$. A fresh retained error then fixes the candidate, so the
positive tilt cancels and each z density has unit SD.

**Step 4.** At cluster depth use the fitted retained cluster shift, or apply step 2
with `C_blk` the integrated cluster covariance and `N_blk` the remaining
integrated variation (integrated within variance plus the sampling
variance from step 3 if sampling is integrated). Both fitted
updates use the original $`V_{ii}`$ in place of $`V_{ii}/w_i`$,
ignoring nonunit powers in the gain and conditional covariance.
Add fresh within and sampling variances to $`H`$ or $`I`$
according to each source's role.

**Step 5.** For product weights split by connected components of `I` because
other factors cancel at each context. For best selection keep whole
publications. Sum the projected rows across blocks and divide by
the number of estimates, also in the batched route.

## What must not change

Keep prediction depth separate from the selection conditioning choices.
Use fitted uncertainty only for retained prediction targets. Replication
always adds the original sampling variance.

## Decisions

None recorded

## Checks

`tests/testthat/test-milestone7-zplot.R` and `tests/testthat/test-zplot.R`.
