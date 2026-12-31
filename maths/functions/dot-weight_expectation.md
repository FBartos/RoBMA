<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Mean of a prior weight component

Computes one contribution to [`.prior_weights()`](dot-prior_weights.md).

| | |
| --- | --- |
| Function | `.weight_expectation()` in [R/prior-weights.R](../../R/prior-weights.R) |
| Refers to | [`.prior_weights()`](dot-prior_weights.md) |
| Referred to by | [`.prior_weights()`](dot-prior_weights.md) |
| Name also occurs in | `.prior_weights()` |

## Model and estimand of the component mean

For the scalar prior $`P`$ on its declared scale compute
$`E[g(X)]=\int g(x)\,dP(x)`$, where $`g(x)=x`$ on the weight
scale and $`g(x)=e^x`$ on the log scale.

## Derivation

**Step 1.** An atom gives its location after mapping. For an ordinary beta
law use $`B(a+1,b)/B(a,b)=a/(a+b)`$.

**Step 2.** For $`X\sim N(m,s^2)`$ without truncation complete the square

```math
x-(x-m)^2/(2s^2)=m+s^2/2-(x-m-s^2)^2/(2s^2).
```

The shifted normal integrates to one, leaving $`\exp(m+s^2/2)`$.

**Step 3.** Otherwise integrate `exp(log_weight + log density)` over the base
support. BayesTools `bt_log_density()` receives `base` and `x`.
On the log scale the inverse Jacobian $`1/w`$ cancels
$`dw=e^x dx`$ because $`w=e^x`$.

## What must not change

Preserve truncation and the scale of integration. A single integral
over the full support can miss a narrow peak and return a finite
value near zero even when the mean is appreciable.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-selection.R`
* `tests/testthat/test-prior-display.R`
