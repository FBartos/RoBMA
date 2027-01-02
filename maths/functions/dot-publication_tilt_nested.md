<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Tilting common and group factors for product selection

Used by `.publication_product()` when the covariance has an exact factor representation.

| | |
| --- | --- |
| Function | `.publication_tilt_nested()` in [R/selected-joint-rng.R](../../R/selected-joint-rng.R) |
| Refers to | none |
| Referred to by | [`.selected_joint_rng()`](dot-selected_joint_rng.md) |
| Name also occurs in | `.publication_product()` |

## Model and estimand of factor sampling under publication

With independent standard normals and group $`g=g(i)`$, let

```math
Y_i=\mu_i+u_i(aZ_0+b_g Z_g+d_i\epsilon_i).
```

The nested plan uses `unit` $`u`$, `parent` $`a`$, `extra` $`b`$
and `sd` $`d`$. The single-factor form uses arbitrary loadings and
independent residuals. The target is this joint law multiplied by the
product of eligible row weights and normalized. Thus, writing
$`A_i(z)=E[w_i(Y_i)|Z=z]`$, the factor density is proportional to
$`\phi(z_0)\prod_g\phi(z_g)\prod_i A_i(z)`$. Exempt rows have $`A_i=1`$.

## Derivation

**Step 1.** `.publication_factor()` solves $`R_{ij}=l_i l_j`$ on the correlation
scale using $`l_i^2=R_{ij}R_{ih}/R_{jh}`$. Restore row SDs for
loadings and residuals. `.publication_nested()` divides by $`u_i u_j`$
for SE or unit scaling. The minimum off-diagonal gives $`a^2`$,
the within-group excess gives $`b_g^2`$, and the diagonal remainder
gives $`d_i^2`$. Check all off-diagonals and positive residuals.

**Step 2.** For a factor cell, write the step expectation as
$`w_{\min}+\sum_j(w_j-w_{\min})P_j`$. Each Gaussian bin probability
is largest at the attainable mean nearest its midpoint, by differentiating
the CDF difference. Use one as a bound at an unbounded optimum.
`.box_envelope()` and `.factor_envelope()` multiply these row bounds
after capping each at one. Monotone steps also admit endpoint bounds.

**Step 3.** For one factor `.publication_tilt()` proposes a cell in proportion to
its Gaussian mass times its bound, then draws a truncated normal.
Accepting with the product of varying $`A_i`$ divided by the bound
leaves the required factor density. Constant terms cancel.

**Step 4.** For nested groups let $`h_g=\prod_{i\in g} A_i`$, with cell bound
$`U_g(z_0,z_g)`$. Let $`T_g(z_0)=\int\phi(t)U_g(z_0,t)\,dt`$
(`log_tp` on the log scale). Groups with no extra loading or just
one eligible row contribute directly to $`h_D(z_0)`$ after integrating
their group factor. Choose a parent bound $`B\ge h_D\prod_g T_g`$.
The proposal relative to independent normals is proportional to
$`B\prod_g U_g/T_g`$. Accept with probability

```math
\frac{h_D\prod_g T_g}{B}\prod_g\frac{h_g}{U_g}.
```

The two ratios have logs `log_z0_ratio` and `log_g_ratio`. Multiplying them
by the proposal leaves exactly the desired tilt.

**Step 5.** Given accepted factors draw selected residuals independently. If
one eligible row was drawn with its group variance integrated, set
$`r=(y_i-\mu_i)/u_i-a z_0`$. Regress $`Z_g`$ on
$`b_g Z_g+d_i\epsilon_i`$ to share a draw with its exempt siblings:

```math
Z_g|r\sim N(b_g r/(b_g^2+d_i^2),d_i^2/(b_g^2+d_i^2)).
```

## What must not change

Include both unbounded cells. Refinement after rejection must preserve an upper bound. Keep shared variation for exempt siblings.

## Decisions

None recorded

## Checks

`tests/testthat/test-phase-ab-regressions.R` and `tests/testthat/test-selected-joint-rng.R`.
