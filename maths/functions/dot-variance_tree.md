<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Variance shares for joint moves

Describe the split of one total SD into variances of the random blocks.

| | |
| --- | --- |
| Function | `.variance_tree()` in [R/sampler-plan.R](../../R/sampler-plan.R) |
| Refers to | none |
| Referred to by | [`.average_scale_nodes()`](dot-average_scale_nodes.md), [`.effect_moves_supported()`](dot-effect_moves_supported.md), [`.marginal_components()`](dot-marginal_components.md) |
| Name also occurs in | `.average_scale_nodes()`, `.marginal_components()`, `.random_effect_moves()` |

## Model and estimand of variance shares for joint moves

Given total SD $`\tau`$ and fractions $`h_k`$, the variance assigned to
block $`j`$ before any switch is
$`w_j\tau^2\prod_{k:p_{jk}=1}h_k\prod_{k:p_{jk}=-1}(1-h_k)`$. The fixed
multiplier is `weights` and the signs are `paths`.

## Derivation

1. Use the declared component paths, a single unsplit root, or the two
   complementary expressions in `rho`.
2. At child index $`i`$ multiply by every preceding remainder and by the
   current share, if one remains. Record zero on unrelated paths.
3. Require free root and share coordinates. Keep fixed multipliers separate from
   the inverse tree, which transforms the unmultiplied leaves.

## What must not change

Keep the original order of the blocks. A fixed variance multiplier rules out a
trade that equates the loading squared with a raw leaf.

## Decisions

None recorded

## Checks

`tests/testthat/test-random-effect-moves.R` and `maths/checks/sampler-plan.py`
