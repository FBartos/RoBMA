<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Mass, moments and tails of a weighted normal row

Used by `.selected_moments()` and [`.sampling_deletion()`](dot-sampling_deletion.md) for a signed outcome or offset.

| | |
| --- | --- |
| Function | `.selection_step()` in [R/selection-delete.R](../../R/selection-delete.R) |
| Refers to | [`.sampling_deletion()`](dot-sampling_deletion.md), [`rm_selection_step()`](rm_selection_step.md) |
| Referred to by | [`.sampling_deletion()`](dot-sampling_deletion.md), [`.studentized()`](dot-studentized.md), [`rm_selection_step()`](rm_selection_step.md) |
| Name also occurs in | `.event_part()`, `.predictive_parts()`, `.selected_moments()`, `.selected_predictive()`, `.selection_error_integral()` |

## Model and estimand of a selection step

Let $`X=\mu+\sigma U`$ with $`U`$ standard normal and step function
$`w(X)=w_j`$ between descending edges $`c_j,c_{j+1}`$. The target law is

```math
P_w(dx)=w(x)P_X(dx)/A,\qquad A=E[w(X)].
```

Return its mean and variance, log mass $`\log A`$ and, at a requested
limit, the log masses on each side before division by $`A`$.

## Derivation

**Step 1.** Standardize the edges to $`a_j=(c_j-\mu)/\sigma`$. The density factor
$`1/\sigma`$ cancels the Jacobian. With standard normal CDF and density
$`\Phi,\phi`$, [`rm_selection_step()`](rm_selection_step.md) sums in log space:

```math
A=\sum_j w_j[\Phi(a_j)-\Phi(a_{j+1})].
```

Split the interval containing `limit` to get `lower` and `upper`.

**Step 2.** Integrate $`u\phi=-\phi'`$ and $`u^2\phi=\phi-(u\phi)'`$.
Interior endpoints combine with differences of adjacent weights:

```math
d_j=(w_j-w_{j+1})\phi(a_{j+1})/A,\quad F=\sum_j d_j,\quad S=\sum_j a_{j+1}d_j.
```

Thus `first` is $`E_w U=F`$ and `second` is $`E_w U^2-1=S`$.
Return $`\mu+\sigma F`$ and $`\sigma^2(1+S-F^2)`$.

**Step 3.** At zero SD take the weight at `mu` directly, putting equality in the
higher interval. The whole atom belongs to the lower tail if it equals `limit`.

## What must not change

Keep unnormalized tail masses. `.selected_moments()` restores the original
direction and skips exempt rows and frames already integrated over errors.

## Decisions

None recorded

## Checks

`tests/testthat/test-influence.R`, `tests/testthat/test-maths-reconstruction.R`.
