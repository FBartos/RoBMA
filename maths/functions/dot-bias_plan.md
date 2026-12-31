<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Common significance partition and prior branch probabilities

Prepares the shared grid used by [`.bias_code()`](dot-bias_code.md) and [`.selection_plan()`](dot-selection_plan.md).

| | |
| --- | --- |
| Function | `.bias_plan()` in [R/bias.R](../../R/bias.R) |
| Refers to | [`.bias_code()`](dot-bias_code.md), [`.selection_plan()`](dot-selection_plan.md) |
| Referred to by | [`.resolve()`](dot-resolve.md), [`prior_none()`](prior_none.md), [`rm::sel::Event::observed()`](rm__sel__Event__observed.md) |
| Name also occurs in | `.resolve()` |

## Model and estimand of the bias mixture

Select branch $`B`$ with $`P(B=j)=a_j/\sum_k a_k`$ for relative
prior masses $`a_j`$. All branches share direction $`d`$, specified
or detected from the median retained outcome. For Gaussian estimates
use the signed upper-tail probability $`p=\Phi(-d y/s)`$ with sampling
SE $`s`$. The common partition must reproduce every branch's local weight.

## Derivation

**Step 1.** Normalize `mass` to `prior`. Use negative `sign` for negative
direction or a negative median under detection, positive otherwise.

**Step 2.** A two-sided threshold $`t`$ satisfies

```math
2\min(p,1-p)\le t\iff p\le t/2\ \text{or}\ p\ge1-t/2.
```

Pool both cuts with the one-sided cuts and endpoints. Each open
interval has constant local rank. Evaluate at its midpoint for `map`.

**Step 3.** For each interior cut $`c`$ use `z` $`=\Phi^{-1}(1-c)=-\Phi^{-1}(c)`$.
`.selection_regions()` starts in bin one and increments for
$`d y<s z`$, also for equality at a reflected cut. Conflicting
inclusions at an observed eligible tie are refused. For product
weights this outcome-scale comparison can differ by rounding from
the specified comparison of $`d y/s`$ with $`z`$.

## What must not change

Assign ties in outcome units. Keep shared and branch-specific reflection flags and physical bins for exempt rows.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-selection.R`
* `tests/testthat/test-selection-target.R`
