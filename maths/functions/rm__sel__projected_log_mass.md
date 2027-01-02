<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Sequential Gaussian approximation of a publication probability

Supplies a deterministic denominator to [`Event::proposal()`](rm__sel__Event__proposal.md).

| | |
| --- | --- |
| Function | `rm::sel::projected_log_mass()` in [src/selection_integrals.cpp](../../src/selection_integrals.cpp) |
| Refers to | [`rm::sel::Event::proposal()`](rm__sel__Event__proposal.md), [`rm::sel::eval_active_row()`](rm__sel__eval_active_row.md), [`rm::sel::exchange_correction()`](rm__sel__exchange_correction.md) |
| Referred to by | [`rm::sel::Event::proposal()`](rm__sel__Event__proposal.md) |
| Name also occurs in | `src/selection_integrals.cpp` |

## Model and estimand of the projected product weight

For signed observations $`X\sim N(m,v)`$ at the rounded proposal
coordinates, approximate $`Z=E[\prod_{i\in E}w_i(X_i)]`$. Here
`m` starts at `sign` times `mu`, `v` at `cov`, and $`E`$ contains the
nonzero `region` rows. The approximation only determines the proposal.

## Derivation

**Step 1.** At row $`i`$, set $`d=\sqrt{v_{ii}}`$ (`sd`) and
$`T=(X_i-m_i)/d`$. With descending thresholds
$`z_k=(c_k\,\mathrm{se}_i-m_i)/d`$, put $`\Delta_k=w_k-w_{k+1}`$.
The row weight is its bottom value plus
$`\sum_k\Delta_k 1(T\ge z_k)`$. Add the log of its expectation
$`M`$ (`mass`) from [`eval_active_row()`](rm__sel__eval_active_row.md) to `log_mass`.

**Step 2.** Integrate $`t\phi(t)=-\phi'(t)`$ and
$`(t^2-1)\phi(t)=-(t\phi(t))'`$ above each threshold. The sums
`a` and `b` give the weighted first and centered second moments.

```math
E_w[T]=a/M,\quad \mathrm{Var}_w(T)=1+b/M-(a/M)^2,\quad a=\sum_k\Delta_k\phi(z_k),\quad b=\sum_k\Delta_k z_k\phi(z_k).
```

**Step 3.** For remaining rows $`J`$, write $`X_J=m_J+v_{Ji}T/d+\epsilon`$
with independent residual covariance $`v_{JJ}-v_{Ji}v_{iJ}/d^2`$.
Weighting affects only $`T`$. Thus `shift` and `change` give

```math
m'_J=m_J+v_{Ji}a/(Md),\qquad v'_{JJ}=v_{JJ}+v_{Ji}v_{iJ}\{b/(Md^2)-(a/(Md))^2\}.
```

**Step 4.** Replace this tilted marginal by a Gaussian with those moments and
repeat. Only the lower triangle is read. Return a failed projection
to the ordinary proposal rule if the moments cannot be formed.

## What must not change

Keep the cross-covariances and the ordering. The fitted numerator and
the auxiliary law in [`exchange_correction()`](rm__sel__exchange_correction.md) use the original inputs.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-exchange.R`
* `tests/testthat/test-corrected-sampler.R`
* `maths/checks/selection-exchange.py`
