<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Estimate deletion with retained sampling errors

Computes the density, tails and moments used by [`.selection_deletion()`](dot-selection_deletion.md).

| | |
| --- | --- |
| Function | `.sampling_deletion()` in [R/selection-delete.R](../../R/selection-delete.R) |
| Refers to | [`.sampling_scores()`](dot-sampling_scores.md), [`.selection_deletion()`](dot-selection_deletion.md), [`.selection_frame()`](dot-selection_frame.md), [`.selection_step()`](dot-selection_step.md) |
| Referred to by | [`.loo_predictive_normal()`](dot-loo_predictive_normal.md), [`.sampling_scores()`](dot-sampling_scores.md), [`.selection_step()`](dot-selection_step.md) |
| Name also occurs in | `.sampling_scores()` |

## Model and estimand of sampling-conditioned deletion

At fixed parameters write $`Y=m+e+u`$,
with independent Gaussian sources $`e\sim N(0,V)`$, $`u\sim N(0,G)`$. If publication is conditioned on effects
of single estimates, $`e`$ includes them and $`V`$ has their variance on its diagonal.
[`.sampling_scores()`](dot-sampling_scores.md) serves effects that estimates share.
Given $`e`$, multiply the law of $`Y`$ by the publication weight
$`W(Y)/A(e)`$, where $`A(e)=E_u W(m+e+u)`$. For deleted row $`i`$
and remaining rows $`R`$, the target is the law of $`Y_i`$ given
$`Y_R=y_R,e_R`$, including the original reporting event. Integrate out
both $`e_i`$ and $`u_i`$.

## Derivation

**Step 1.** Under the Gaussian base, the retained values of each source are known:
`sampled_error` for errors and `residual` for integrated effects. For
covariance $`K`$ and values $`r_R`$, `.condition_one()` subtracts
the linear projection. The residual is independent of the retained values:

```math
b=K_{iR}K_{RR}^{+},\qquad h=b r_R,\qquad v=K_{ii}-bK_{Ri}.
```

Use the inverse on the positive eigenspace. Call these pairs `error`
and `effect`. Set `origin` to $`o=m_i+h_e+h_u`$.

**Step 2.** For direction $`s=\pm1`$, set $`T=s(e_i-h_e)`$ and
$`X=s(Y_i-o)`$. Thus $`T\sim N(0,a)`$, $`X|T=t\sim N(t,b)`$
with $`a=v_e,b=v_u`$. Write $`w(x)`$ for the product factor or
rank-capped best weight at $`o+sx`$. Retained factors constant in
$`x,t`$ cancel. With $`A(t)`$ evaluated at $`e_i=h_e+st`$,
define $`B(t)=E[w(X)|T=t]`$ under this base. The conditional joint law
is the base law times $`w(x)/[A(t)D]`$, where

```math
D=E_T[B(T)/A(T)].
```

[`.selection_step()`](dot-selection_step.md) gives $`B`$. `log_normalizer` uses the full
integrated covariance and the original mean before conditioning on
$`u_R`$. For an independent product factor we can take $`A=B`$.

**Step 3.** The density requires $`a+b>0`$. If both variances vanish,
`.sampling_deletion()` raises `RoBMA_unavailable` before testing
for cancellation. Completing the square gives

```math
T|X=z\sim N(az/(a+b),ab/(a+b)),\qquad z=s(y_i-o).
```

The sign change has unit absolute Jacobian. With $`\phi_v`$ the centered
normal density of variance $`v`$, the log score is

```math
\log\phi_{a+b}(z)+\log w(z)+\log E[1/A(T)|X=z]-\log D.
```

The last two terms are `out[1]` from `.selection_error_integral()`.
If $`a=0`$, fix $`T=0`$ and normalize the step law directly.
If $`b=0`$, mix the point masses $`X=T`$ over the error law.

**Step 4.** Mix the step means $`m_t`$ and variances $`v_t`$ with probability
$`dP_*(t)=B(t)dP_T(t)/(A(t)D)`$. For $`c=E_* m_T`$, return
$`o+sc`$ and $`E_*[v_T+(m_T-c)^2]`$. Replace $`B(t)`$ in
$`D`$ by either tail mass and divide by $`D`$ for that probability.
Swap tails for negative direction.

**Step 5.** Hermite nodes use log probability `log_q`. Adaptive integration splits
at transitions and restores each local log scale. Shifting a standard
normal node $`x`$ by $`d`$ for a rare tail adds the log density ratio
$`-d(x+d/2)`$. If the tilt cancels, use the base law directly.

## What must not change

Remove the deleted error even for constant weights. Preserve both retained
sources separately. The reciprocal is inside the expectation and the two
expectations use different error laws.

## Decisions

None recorded

## Checks

`maths/checks/selection-conditioning.wl`, `tests/testthat/test-maths-reconstruction.R` and `tests/testthat/test-cluster.R`.
