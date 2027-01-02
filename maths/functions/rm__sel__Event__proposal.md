<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Coarse normalizer for a corrected transition

Supplies `Event::proposal_logpdf()` alongside the rank-one and nested variants.

| | |
| --- | --- |
| Function | `rm::sel::Event::proposal()` in [src/selection_integrals.cpp](../../src/selection_integrals.cpp) |
| Refers to | [`rm::sel::Event::evaluate()`](rm__sel__Event__evaluate.md), [`rm::sel::Event::factor_integral_ptr()`](rm__sel__Event__factor_integral_ptr.md), [`rm::sel::Event::proposal_dense()`](rm__sel__Event__proposal_dense.md), [`rm::sel::projected_log_mass()`](rm__sel__projected_log_mass.md) |
| Referred to by | [`rm::sel::projected_log_mass()`](rm__sel__projected_log_mass.md), [`rm_eval_selection_proposal()`](rm_eval_selection_proposal.md) |
| Name also occurs in | `.cluster_prior_average()`, `.merge_ordinate_plans()`, `.robma_ordinate_plan()`, `.z_unit_rank()`, `src/mv_postfit.cpp`, `src/paired.cpp`, `src/selection_event.h`, `src/selection_exchange.h`, `src/selection_integrals.cpp`, `src/selection_jags.cpp`, `src/selection_paths.h`, `src/selection_types.h`, `src/surrogate.h` |

## Model and estimand of the surrogate likelihood

With Gaussian candidate $`N(m,C)`$ and step weights $`w`$, the full
denominator is $`Z=E[H_w(X)]`$. The proposal substitutes a deterministic
$`\tilde Z`$ in [`Event::evaluate()`](rm__sel__Event__evaluate.md). At fixed graph coordinates

```math
\log L-\log\tilde L=\log\tilde Z-\log Z.
```

The sampler corrects against the full target.

## Derivation

**Step 1.** Keep the full rule for singletons, low rule caps, unit weights or
no varying eligible coordinates. Otherwise set `request.used`.
With `unit` $`=\max_i\mathrm{se}_i`$, use grid steps in units of
`unit`, its square and one for means, variances and log weights.

**Step 2.** `grid_point` rounds means and logs of positive weights to
the nearest grid coordinate. For diagonal variance and step $`h>0`$ use

```math
\tilde C_{ii}=\mathrm{se}_i^2+h\left\lceil(C_{ii}-\mathrm{se}_i^2)/h\right\rceil.
```

Zero spacings leave inputs alone. Keep off-diagonals and deterministic
rows. `proposal_r1` subtracts squared loadings to recover residual
variance. `proposal_nested` adds the diagonal change divided by squared
row units to the residual variance and recomputes transition width.

**Step 3.** For an eligible product block, use [`projected_log_mass()`](rm__sel__projected_log_mass.md) at the
rounded inputs, irrespective of the integration budget. If the
projection fails or is inapplicable, continue with the usual rule.

**Step 4.** `proposal_integral` tries a factor, then nested representations and
[`Event::proposal_dense()`](rm__sel__Event__proposal_dense.md). `proposal_factor_integral` uses the
[`Event::factor_integral_ptr()`](rm__sel__Event__factor_integral_ptr.md) Hermite sum with one fewer candidate
rule if the cap exceeds one. A failed coarse calculation can use
$`\tilde Z=1`$. Grouped log denominators add.

## What must not change

Only the denominator is approximated. Preserve zero weights, the observed numerator and the Gaussian density at the original point.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-exchange.R`
* `tests/testthat/test-corrected-sampler.R`
* `tests/testthat/test-stageb-proposal.R`
