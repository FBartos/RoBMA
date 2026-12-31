<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The GLS leverage and residual sums

Accumulates draw-specific diagnostics for [`.gls_geometry()`](dot-gls_geometry.md).

| | |
| --- | --- |
| Function | `rm_mv_gls_geometry()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`.gls_geometry()`](dot-gls_geometry.md) |
| Referred to by | [`rm_mv_vif()`](rm_mv_vif.md) |
| Name also occurs in | `.gls_geometry()`, `src/mv_postfit.cpp`, `src/paired.cpp` |

## Model and estimand of the GLS leverage and residual sums

At each requested draw let $`M=LL^\top`$ be the covariance used for fitting
and $`X`$ the member design basis. For $`Y\sim N(X\beta,M)`$
return sums of the diagonal of the GLS hat matrix $`H`$. When requested
also sum residuals, their SDs and their standardized values. Marginal
residuals are $`(I-H)y`$. Estimate residuals are fitted sampling errors
$`VM^{-1}(I-H)y`$ for sampling covariance $`V`$.

## Derivation

**Step 1.** Whiten `basis` by block and factor $`Z=L^{-1}X=Q_z R`$ by thin QR.
Least squares projects the whitened outcome onto `Qz`. Back on the
outcome scale this gives

```math
H=LQ_zQ_z^\top L^{-1}=UW^\top,\qquad U=LQ_z,\quad W=L^{-\top}Q_z.
```

**Step 2.** Each leverage is the dot product of corresponding rows of `U` and `W`.
Form `resid` $`=y-U(W^\top y)`$. Gaussian regression of sampling
noise on the total residual multiplies this by $`VM^{-1}`$ for
`resid_est`.

**Step 3.** In whitened coordinates the residual covariance is $`I-Q_zQ_z^\top`$.
Map it back by $`A=L`$ or $`A=VL^{-\top}`$ (`Av` transposed).
For row $`a_i`$ of $`A`$, `projected` computes

```math
v_i=\|a_i\|^2-\|a_iQ_z\|^2=\|a_i-a_iQ_zQ_z^\top\|^2.
```

**Step 4.** Use the last form near cancellation. If a covariance row touches only
indicators in the design, its residual and SD vanish identically.
Otherwise accumulate $`r_i,\sqrt{v_i},r_i/\sqrt{v_i}`$ in `totals`.

## What must not change

Leave a structurally zero residual's standardized value undefined.
With case powers, [`.gls_geometry()`](dot-gls_geometry.md) uses the fitting projection but computes
residual variances in R using the original observation covariance.
Average after standardization.

## Decisions

None recorded

## Checks

* `tests/testthat/test-influence.R`
* `tests/testthat/test-phase-ab-regressions.R`
