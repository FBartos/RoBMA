<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Effect measures and their density Jacobians

Converts a location draw or a point on a density curve to display units.

| | |
| --- | --- |
| Function | `.effect_transform()` in [R/transform.R](../../R/transform.R) |
| Refers to | none |
| Referred to by | [`.prior_density_parts()`](dot-prior_density_parts.md), [`.transform_posterior()`](dot-transform_posterior.md), [`summary.marginal_means.brma()`](summary.marginal_means.brma.md) |
| Name also occurs in | `.est_effect()`, `.mixture_intervals()`, `.prior_density_parts()`, `.transform_bounds_pair()`, `.transform_posterior()`, `marginal_means.brma()`, `predict.brma()`, `summary.marginal_means.brma()` |

## Model and estimand of the displayed effect

For a prior or posterior draw $`X`$, display $`Y=g(X)`$.
The conversion convention relates the standardized difference $`d`$,
correlation $`r`$, Fisher value $`z`$ and log odds ratio $`\ell`$ by

```math
r=\frac{d}{\sqrt{d^2+4}},\qquad z=\operatorname{atanh}(r),\qquad \ell=\frac{\pi}{\sqrt{3}}d.
```

These are fixed display conversions. They use no study-specific group sizes.
For a log ratio, `EXP` displays the ratio. For a positive scale, `LOG`
displays its natural logarithm. The fitted law stays in its original units.

## Derivation

**Step 1.** Substitute $`r=\tanh z`$ into $`d=2r/\sqrt{1-r^2}`$. Since
$`1-\tanh^2 z=1/\cosh^2 z`$, the four coordinates and their
derivatives with respect to $`z`$ are

```math
h(z)=(2\sinh z,\tanh z,z,2\pi\sinh z/\sqrt{3}),
```

```math
h'(z)=(2\cosh z,1/\cosh^2 z,1,2\pi\cosh z/\sqrt{3}).
```

**Step 2.** Invert the source coordinate to get `z` from `x`. For SMD and OR
use $`\operatorname{asinh}(x/2)`$ and
$`\operatorname{asinh}(x\sqrt{3}/(2\pi))`$, respectively.
A converted correlation must satisfy $`|x|<1`$. With `measure`
indexed by $`i`$ and `to` by $`j`$, set $`u=h_j(z)`$.
The ratio of `rate` values gives $`du/dx=h'_j(z)/h'_i(z)`$.
Without conversion, $`u=x`$ and the derivative is one.

**Step 3.** Multiply `slope` by $`\exp u`$ for `EXP` on log OR, RR, HR,
IRR or an internal log SD ratio, or by $`1/u`$ for `LOG`.
Each map is increasing, so differentiating
$`F_Y(g(x))=F_X(x)`$ gives

```math
f_Y(g(x))=f_X(x)/g'(x),\qquad P(Y=g(x))=P(X=x).
```

## What must not change

Return the forward derivative. Divide continuous heights by it once.
Move atoms without rescaling their probabilities. For plot limits,
`.invert_display_xlim()` undoes the link first and swaps the coordinates.
Its endpoint offsets and `.safe_transform_source_bounds()` only select
a plotting range for `.prior_cover_range()`.

## Decisions

None recorded

## Checks

* `maths/checks/effect-transform.wl`
* `tests/testthat/test-maths-marginal-means.R`
* `tests/testthat/test-density.R`
