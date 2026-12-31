<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Replicating a Gaussian publication event

Generates joint outcomes for [`.selection_predict()`](dot-selection_predict.md) and `.selection_replication()`.

| | |
| --- | --- |
| Function | `.selected_joint_rng()` in [R/selected-joint-rng.R](../../R/selected-joint-rng.R) |
| Refers to | [`.publication_anchor()`](dot-publication_anchor.md), [`.publication_tilt_nested()`](dot-publication_tilt_nested.md), [`.selection_predict()`](dot-selection_predict.md), [`rm_selected_joint_rng_block()`](rm_selected_joint_rng_block.md) |
| Referred to by | [`.publication_anchor()`](dot-publication_anchor.md), [`.selection_predict()`](dot-selection_predict.md), [`rm_selected_joint_rng_block()`](rm_selected_joint_rng_block.md) |
| Name also occurs in | `.selection_predict()`, `.selection_replication()` |

## Model and estimand of joint response draws

For each supplied context let $`P=N(\mu,M)`$ be the candidate
distribution with location shifts from retained sources and covariance
from integrated sources. A fresh publication event has law

```math
P_{\rm pub}(dy)=W(y)P(dy)/E_P W(Y).
```

Product selection multiplies eligible bin weights. Best selection uses
one weight per publication at its smallest eligible p-value. Empty events
and unselected branches have $`W=1`$. The draw includes exempt rows.

## Derivation

**Step 1.** Split only across independent blocks. Scaling all weights by their
maximum changes numerator and denominator by the same factor. For
a constant positive tilt use `.gaussian_sample()` for a deviation
with covariance $`M`$. A fixed block returns its mean.

**Step 2.** For a Gaussian row with conditional center $`c`$, SD $`d`$ and
direction $`s`$, `.publication_intervals()` maps descending z cuts
to $`a_j=(\mathrm{se}_i z_j-sc)/d`$. The signed standardized
density is standard normal since the Jacobian is $`d`$.
Draw a bin proportional to

```math
w_j[\Phi(a_j)-\Phi(a_{j+1})].
```

`.publication_innovation()` interpolates uniformly between its CDF
endpoints, inverts, and restores direction. Reflect right tails first.

**Step 3.** Best events use [`.publication_anchor()`](dot-publication_anchor.md). Product blocks first try
[`rm_selected_joint_rng_block()`](rm_selected_joint_rng_block.md). `.publication_product()` cancels
positive deterministic factors and uses the factor methods described
in [`.publication_tilt_nested()`](dot-publication_tilt_nested.md) where available.

**Step 4.** Otherwise order eligible rows first. With $`M=LL^\top`$, the next
center is $`\mu_i+\sum_{j<i}L_{ij}\epsilon_j`$ and SD is
$`L_{ii}`$. The selected conditional proposal multiplies the base
by $`\prod_i w_i/A_i`$, where $`A_i`$ sums the bin masses in
step 2. Accept each dependent step with probability $`A_i`$.
This cancels all varying denominators. Complete exempt innovations
with ordinary normals, apply $`L`$, and undo the permutation.
Singular blocks can instead use the anchor proposal.

## What must not change

Use the original SE for selection. Preserve joint dependence and the
fresh event. The stated block budget is `max_points_per_scramble` times
`scrambles`. The native product sampler caps attempts at ten million,
but unhandled draws can restart in R with the full budget even after
native exhaustion. Exhausting the R loop raises `RoBMA_publication_rng_error`.

## Decisions

None recorded

## Checks

`tests/testthat/test-selected-joint-rng.R` and `tests/testthat/test-maths-reconstruction.R`.
