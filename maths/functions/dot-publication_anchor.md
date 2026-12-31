<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint publication sampling from a selected anchor

Used for best-result events and singular product blocks in [`.selected_joint_rng()`](dot-selected_joint_rng.md).

| | |
| --- | --- |
| Function | `.publication_anchor()` in [R/selected-joint-rng.R](../../R/selected-joint-rng.R) |
| Refers to | [`.selected_joint_rng()`](dot-selected_joint_rng.md) |
| Referred to by | [`.selected_joint_rng()`](dot-selected_joint_rng.md) |
| Name also occurs in | `.publication_product()`, `.selected_joint_rng()` |

## Model and estimand of the anchor proposal

For $`Y\sim P=N(\mu,M)`$ let $`w_i(Y_i)`$ be eligible row
weights scaled to a maximum of one. Write $`A_i=E_P w_i(Y_i)`$.
The required law is $`W(y)dP(y)/E_P W(Y)`$, where $`W`$ is either
the product of eligible weights or the weight of the eligible row
with the smallest p-value in this publication.

## Derivation

**Step 1.** Given anchor $`j`$, draw its marginal tilted by $`w_j/A_j`$.
For a base Gaussian deviation `noise` and selected deviation `target`,
replace the deviation vector by

```math
\epsilon+M_{\cdot j}(\mathrm{target}-\epsilon_j)/M_{jj}.
```

This preserves the Gaussian residual independent of coordinate $`j`$.
For a fixed anchor leave the vector alone. The proposal relative to
$`P`$ is now $`w_j/A_j`$, including on singular support.

**Step 2.** For a product choose the smallest `log_mass` and accept with
$`\prod_{i\ne j} w_i`$. This leaves $`W/A_j`$ relative to $`P`$.

**Step 3.** For best selection mix anchors with probabilities $`A_j/\sum_i A_i`$.
The mixture has relative density $`\sum_i w_i/\sum_i A_i`$.
Accept with probability $`W/\sum_i w_i`$, at most one since the
winner contributes to the sum. Both routes leave a constant times
$`W`$, hence the required distribution after acceptance.

## What must not change

Rank by p-value even when a better rank carries less weight. Exempt coordinates share the conditional update.

## Decisions

None recorded

## Checks

`tests/testthat/test-selected-joint-rng.R` and `tests/testthat/test-maths-reconstruction.R`.
