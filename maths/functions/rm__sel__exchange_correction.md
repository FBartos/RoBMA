<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Exchange correction for a reversible proposal

Returns the log correction used by [`rm_eval_selection_proposal()`](rm_eval_selection_proposal.md).

| | |
| --- | --- |
| Function | `rm::sel::exchange_correction()` in [src/selection_exchange.h](../../src/selection_exchange.h) |
| Refers to | [`rm_eval_selection_proposal()`](rm_eval_selection_proposal.md) |
| Referred to by | [`.dense_selection_exchange()`](dot-dense_selection_exchange.md), [`rm::sel::ExchangeLaw::propose()`](rm__sel__ExchangeLaw__propose.md), [`rm::sel::ExchangeLaw::score()`](rm__sel__ExchangeLaw__score.md), [`rm::sel::projected_log_mass()`](rm__sel__projected_log_mass.md), [`rm_eval_selection_proposal()`](rm_eval_selection_proposal.md) |
| Name also occurs in | `src/selection_exchange.h`, `src/selection_integrals.cpp`, `src/selection_jags.cpp` |

## Model and estimand of the extended selection target

At endpoints $`s=0,1`$ let $`B_s`$ (`base` on the log scale) be the
Gaussian density at `y` times its observed publication weight. Write
$`H_s(z)`$ for the product at the auxiliary outcome $`m_s+L_s z`$,
$`Z_s=\int\phi_I H_s`$ and $`p_s=\phi_I H_s/Z_s`$.
The fitted block contributes $`B_s/Z_s`$. The reversible sweep uses
a positive surrogate score $`T_s`$ (`proposal` on the log scale).
Its reverse-to-forward probability contributes $`T_0/T_1`$ for
this block. The ordinary correction is
$`C Z_0/Z_1`$, where $`C=B_1T_0/(B_0T_1)`$.

## Derivation

**Step 1.** Pair the forward direction with the opposite coin in the reverse
move. For `sets` $`N=16`$, write $`r_i=H_0(z_i)/H_1(z_i)`$.
At fixed chain state $`x`$ attach a proposal $`y'`$ with kernel
$`q(x,dy')`$, auxiliary draws and a distinguished index $`i`$.
The two extended target measures, omitting the common fair coin, are

```math
\pi(dx)q(x,dy')\prod_j p_1(z_j)\frac{r_i}{\sum_j r_j},\qquad \pi(dy')q(y',dx)\frac{p_0(z_i)}{N}\prod_{j\ne i}p_1(z_j).
```

Both marginalize to the corresponding posterior proposal flow.

**Step 2.** Their ratio contains $`p_0(z_i)/p_1(z_i)=r_i Z_1/Z_0`$.
This cancels both the unknown normalizers and the distinguished
weight. The contribution is $`C\sum_j r_j/N`$, independent
of the index. Draw all sets at the proposal and omit the index.

**Step 3.** With `reverse` set, swap endpoints in the second measure. By symmetry
put the distinguished draw first, at the proposal, and draw the
other $`N-1`$ at the start. Invert the opposite ratio to obtain
$`C/\left(N^{-1}\sum_j r_j^{-1}\right)`$. Accumulate with `Event::logadd()`.
Use one coin across children, multiply their ratios and apply a
single Metropolis test. The two accepted flows are their common minimum.

**Step 4.** Before simulation check both endpoints for positive weights, dense
product structure and integrated sampling. The surrogate estimate of
success (`log_probability`) selects the envelope at or below
$`10^{-4}`$. It need not predict the true cost. If the required
envelope is unavailable, `exact` uses the original integrated scores.

**Step 5.** For per-attempt success $`a_s`$, the probability of a draw within
`attempts` $`M`$ is $`h_s=1-(1-a_s)^M`$. Summing the geometric
waiting probabilities gives joint success density $`h_s p_s(z)`$.
Thus the cap selects the route independently of accepted values.
Always request one extra, discarded draw at the start. Forward success
then has probability $`h_1^N h_0`$, identical to the paired reverse
move. The other pair has probability $`h_0^N h_1`$. Each failure
probability also matches, so on failure integrate the entire block.

## What must not change

Use unrounded endpoints and preserve the common coin, reciprocal of
the reverse average, and discarded draw. An integration error must
propagate. A capped attempt still counts as simulation.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-exchange.R`
* `tests/testthat/test-corrected-sampler.R`
* `maths/checks/selection-exchange.py`
* `maths/checks/selection-discard.cpp`
