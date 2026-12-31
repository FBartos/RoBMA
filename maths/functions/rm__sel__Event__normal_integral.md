<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Split integration over one standard normal

Fallback for [`Event::factor_integral_ptr()`](rm__sel__Event__factor_integral_ptr.md) and [`Event::nested()`](rm__sel__Event__nested.md).

| | |
| --- | --- |
| Function | `rm::sel::Event::normal_integral()` in [src/selection_event.h](../../src/selection_event.h) |
| Refers to | [`rm::sel::Event::factor_integral_ptr()`](rm__sel__Event__factor_integral_ptr.md), [`rm::sel::Event::nested()`](rm__sel__Event__nested.md) |
| Referred to by | [`rm::sel::Event::factor_integral_ptr()`](rm__sel__Event__factor_integral_ptr.md), [`rm::sel::Event::nested()`](rm__sel__Event__nested.md) |
| Name also occurs in | `src/selection_event.h`, `src/selection_integrals.cpp` |

## Model and estimand of the latent normal integral

For a nonnegative conditional weight $`h(z)\le B`$ and
$`Z\sim N(0,1)`$, compute

```math
\log E[h(Z)]=\log\int_{\mathbb R} h(z)\exp(-z^2/2)\,dz/\sqrt{2\pi}.
```

## Derivation

**Step 1.** Outside `limit` $`L`$, the omitted integral is at most
$`2B\Phi(-L)\le B\exp(-L^2/2)`$. Start at 12 or enlarge it using
`low`, a log lower bound, and the log tolerance.

**Step 2.** Split at `knots` and even integers. Subdivide each piece into `div` parts.
For midpoint $`m`$ and half-width $`a`$, put $`z=m+a x`$.
The eight Legendre nodes on each part contribute

```math
\sum_{x\in\{\pm x_1,\ldots,\pm x_4\}} a\,w_{|x|}\,\varphi(m+a x)\,h(m+a x).
```

Here `w` pairs each positive node with its reflection. `logadd` factors
out the larger exponential to accumulate the log sum.

**Step 3.** Double `div` and compare successive log sums. Require a small tail
relative to the estimate or below the inner absolute threshold.
Two negligible estimates and a negligible tail also suffice for an inner
integral. Enlarge the domain on retry. Fail if unresolved.

## What must not change

Keep the Jacobian `half`. Successive agreement measures convergence and does not bound interior error.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-selection.R`
* `tests/testthat/test-selection-grouped.R`
