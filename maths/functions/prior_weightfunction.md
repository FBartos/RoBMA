<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Step selection by significance

Binds a weight prior to the candidate law and publication rule in [`.selection_plan()`](dot-selection_plan.md).

| | |
| --- | --- |
| Function | `prior_weightfunction()` in [R/bias.R](../../R/bias.R) |
| Refers to | [`.selection_plan()`](dot-selection_plan.md), [`rm::sel::Event::observed()`](rm__sel__Event__observed.md), [`wf_cumulative()`](wf_cumulative.md), [`wf_fixed()`](wf_fixed.md), [`wf_independent()`](wf_independent.md) |
| Referred to by | [`wf_cumulative()`](wf_cumulative.md), [`wf_fixed()`](wf_fixed.md), [`wf_independent()`](wf_independent.md) |
| Name also occurs in | `.psma()`, `.resolve()` |

## Model and estimand of the selection mechanism

For a Gaussian candidate $`Y`$ conditional on retained sources, let
$`z_i=dY_i/s_i`$, using direction $`d`$ and sampling SE $`s_i`$.
Use $`p_i=\Phi(-z_i)`$ or $`2\Phi(-|z_i|)`$ for one or two sides.
`steps` divides these p-values into intervals in increasing order with
relative weights $`\omega_j`$. Publication reweights the candidate law

```math
dP_{\rm pub}(y)=H(y)\,dP(y)/E_P[H(Y)].
```

The denominator must be positive for almost every retained context.
[`.selection_plan()`](dot-selection_plan.md) does not enforce this for independent point
priors at zero when sampling error is retained.

## Derivation

1. With `size` equal to the number of cuts plus one, anchor the
   most significant interval at one. Use [`wf_cumulative()`](wf_cumulative.md), [`wf_fixed()`](wf_fixed.md)
   or [`wf_independent()`](wf_independent.md) for the other local weights.
2. `model` specifies the retained sources. [`Event::observed()`](rm__sel__Event__observed.md) multiplies
   eligible weights or takes one weight per publication at its smallest
   eligible p-value. Integrating the numerator gives the denominator.

## What must not change

Keep relative publication weights separate from prior model mass.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-grouped.R`
* `tests/testthat/test-selection-target.R`
