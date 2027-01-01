<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Propriety under publication selection

Screens one branch for divergence caused by small or large publication weights.

| | |
| --- | --- |
| Function | `.selection_propriety()` in [R/jeffreys.R](../../R/jeffreys.R) |
| Refers to | none |
| Referred to by | [`.check_improper()`](dot-check_improper.md) |
| Name also occurs in | `.check_improper()` |

## Model and estimand of the selection tail screen

For a branch with interval weights $`\omega_k`$, the default
selected row density is $`f(y)\omega_{k(y)}/\sum_k\omega_k P_f(k)`$.
Check whether normalization can offset likelihood decay over the
$`p`$ flat effects and the heterogeneity SD $`t`$. The SD prior
uses the model before selection.

## Derivation

**Step 1.** Skip nonselection and cumulative branches. Also return `proper`
for product weights with diagonal sampling errors integrated,
all random effects retained and no one-sided cutoff hit.

**Step 2.** For one-sided selection, exempt rows and observations in the last
bin constrain the flat effects. Subtract the rank of their design
from `p` to get `free`. A mean of order $`t^2`$ can make the
observed tail probability exponentially small in $`t^2`$.
A zero last weight or a negative log weight of order $`t^2`$
can cancel that loss. Use `small` zero for a zero atom unless
the last bin is occupied, which skips this test. For log weights
use the left tail index and otherwise use infinity.
For positive `free` compare growing volume with prior cost.

```math
2\,\mathrm{free}\ge 2\,\mathrm{small}+\mathrm{tau\_tail}.
```

Refusal requires this inequality, the default product model with
integrated estimate effects, no correlated estimate kernel, no pinned
rows and a common shift in the flat design. Fixed weights stop here.

**Step 3.** For means of order $`t`$, a bounded interval has probability
of order $`1/t`$. For a weight of order $`t`$ the selected
density inside can stay of constant order. For total likelihood
power $`W_k`$ in that bin, compare the cost of a large weight
(index `large`) with the ordinary decay $`t^{-W_k}`$.
Set `large` to the upper tail index of the weight. On the log
scale a finite index gives zero, light or upper-bounded laws
give infinity and other cases are unknown. Infinity ends the screen.

**Step 4.** Sum powers outside these bins into $`W_0`$. With zero as a
lower bound for an unknown index, compute `volume` as

```math
p-W_0-\sum_k\min(W_k,\mathrm{large})-\mathrm{tau\_tail}.
```

A negative exponent leaves the earlier decision unchanged. Otherwise
refuse only for the simple default model (no `V`, clustering or scale
regression) with a known index and either positive volume or positive
index. Other nonnegative cases are uncertain.

## What must not change

Keep the observed bin, exemptions, direction and conditioning rule.
A row exactly at a cutoff can have unbounded conditional density.
The screen returns uncertainty for unresolved cases.

## Decisions

None recorded

## Checks

`tests/testthat/test-jeffreys.R`.
