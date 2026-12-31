<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Jacobian from a component size to a prior probability

Combines the share density and the inverse derivative before taking
endpoint limits.

| | |
| --- | --- |
| Function | `.split_log_density_combined()` in [R/density-scalar.R](../../R/density-scalar.R) |
| Refers to | none |
| Referred to by | [`.scalar_plan()`](dot-scalar_plan.md) |
| Name also occurs in | `.scalar_plan()` |

## Model and estimand of the share Jacobian

Given the other factors, let `total` be $`B>0`$ on the requested
scale. For oriented variance fraction $`U`$ with density $`f`$,
the size is $`Y=B\sqrt U`$ for an SD or $`Y=BU`$ for variance.
Return $`\log|dq/dy|`$ for $`q=F_U(U)`$, with zero density
outside the mapped support.

## Derivation

**Step 1.** For $`r=y/B`$, `p` is $`r^2`$ or $`r`$. Differentiating gives

```math
J_{\rm SD}=\frac{2r}{B} f(r^2),\qquad J_{\rm var}=\frac{1}{B}f(r).
```

`.split_law()` supplies the oriented density for regular products.

**Step 2.** Write $`f(u)=C u^{a-1}h(u)`$. For oriented Beta shapes
$`a,b`$, $`h(u)=(1-u)^{b-1}`$ and
$`C^{-1}=\mathrm B(a,b)\Pr(l\le U_0\le h_0)`$
for the untruncated oriented law $`U_0`$ and oriented limits
$`l,h_0`$. For forward Gamma shape $`a`$ and rate $`\lambda`$,
$`h(u)=e^{-\lambda u}`$ and the corresponding denominator is
$`\Gamma(a)\Pr(l\le U_0\le h_0)/\lambda^a`$.
Recover `log_c` by subtracting the original log kernel from
`BayesTools::bt_log_density()` at the original midpoint `x0`.

**Step 3.** Collect like powers before evaluating `t1` and `t2`:

```math
J_{\rm SD}=(2C/B)r^{2a-1}h(r^2),\qquad J_{\rm var}=(C/B)r^{a-1}h(r).
```

A zero exponent gives log factor zero even at the boundary.
For a forward beta-prime share with $`a=1/2`$, the generic
log formula adds opposite infinities at zero and returns `NaN`
despite the finite SD limit $`2C/B`$.

## What must not change

Keep the truncation probability and combine cancelling powers before
evaluating at zero. A singular share density can give finite SD density.

## Decisions

None recorded

## Checks

`maths/checks/density-scalar-tests.wl`, `maths/checks/density-m10-variance.wl`,
`tests/testthat/test-maths-scalar-tests.R` and `tests/testthat/test-maths-scalar-tests-variance.R`.
