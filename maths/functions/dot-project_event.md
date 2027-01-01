<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Projecting a complete publication event onto one z score

General Gaussian calculation used by `.project_part()` and [`.selection_z_density()`](dot-selection_z_density.md).

| | |
| --- | --- |
| Function | `.project_event()` in [R/selection-projection.R](../../R/selection-projection.R) |
| Refers to | [`.selection_z_density()`](dot-selection_z_density.md), [`rm::sel::Projection::run()`](rm__sel__Projection__run.md) |
| Referred to by | [`.selection_z_density()`](dot-selection_z_density.md), [`rm::sel::Projection::run()`](rm__sel__Projection__run.md) |
| Name also occurs in | `.project_part()`, `.selection_z_density()` |

## Model and estimand of a marginal selected z density

Let $`C\sim N(m,H)`$ be the context and $`Y=C+U`$ with independent
$`U\sim N(0,I)`$ before publication. Here $`I`$ denotes the integrated
covariance. At each context the reporting weight $`W`$ is the product
of eligible bin weights or of the weights at the smallest eligible p-value
per publication. Tilt the Gaussian law by $`W(Y)/A(C)`$, where
$`A(c)=E[W(Y)|C=c]`$. The target is the density of
$`Z_i=Y_i/s_i`$ for original SE $`s_i`$, averaged over contexts.

## Derivation

**Step 1.** Fix $`y=s_i z`$ and $`v=H_{ii}+I_{ii}`$. The Gaussian base
contributes `base` $`=s_i\phi_v(y-m_i)`$ including the Jacobian,
where $`\phi_v`$ has variance $`v`$. Conditioning this base gives

```math
f_i(z)=s_i\phi_v(y-m_i)E\left[\frac{E[W(Y)|C,Y_i=y]}{A(C)}\mid Y_i=y\right].
```

**Step 2.** Since $`\mathrm{Cov}(C,Y_i)=H_{\cdot i}`$, Gaussian regression
gives `center` and `residual` for the outer expectation:

```math
C|Y_i=y\sim N(m+H_{\cdot i}(y-m_i)/v,\ H-H_{\cdot i}H_{i\cdot}/v).
```

Use the positive eigenvectors scaled by square roots of eigenvalues
for `root`. `.projection_rule()` supplies a single point, Hermite
nodes or shifted Halton points mapped through the normal quantile.

**Step 3.** At `context` $`c`$, regress $`U`$ on $`U_i`$. With
`ratio` $`r=I_{\cdot i}/I_{ii}`$, the numerator uses `candidate`
$`c+r(y-c_i)`$ and `conditional` $`I-rr^\top I_{ii}`$.
When $`I_{ii}=0`$, the context already fixes that coordinate and
$`r=0`$. At a cut, the code substitutes a bin representative only
for the displayed coordinate, so a deterministic sibling tied at a
cut can take its endpoint weight instead of the one-sided limit.

**Step 4.** Subtract the two `.selection_native()` log masses and exponentiate
before averaging. A constant positive tilt leaves `base` unchanged.
`.project_part()` tries [`Projection::run()`](rm__sel__Projection__run.md) via `rm_projection()` first and sums these row
densities if the factor calculation is unavailable.

## What must not change

Follow the conditional support to the requested side of a cut for all
tied coordinates. Keep selection on correlated siblings when the
query is exempt. A zero-weight query can still be
reported under best selection if a sibling wins.

## Decisions

None recorded

## Checks

`tests/testthat/test-zplot.R`, `tests/testthat/test-maths-reconstruction.R` and `maths/checks/selection-conditioning.wl`.
