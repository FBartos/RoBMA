<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# PEESE slope prior

Declares the regression adjustment used by [`.bias_code()`](dot-bias_code.md) and [`.observation_code()`](dot-observation_code.md).

| | |
| --- | --- |
| Function | `prior_PEESE()` in [R/bias.R](../../R/bias.R) |
| Refers to | [`.bias_code()`](dot-bias_code.md), [`.observation_code()`](dot-observation_code.md) |
| Referred to by | none |
| Name also occurs in | `.psma()`, `.resolve()` |

## Model and estimand of the PEESE slope

In the PEESE branch the Gaussian location for an eligible row with
sampling SE $`s_i`$ and expected direction $`d=\pm1`$ is

```math
m_i=\mu_i+d\,\beta_{\rm PEESE}s_i^2.
```

Exempt rows keep $`\mu_i`$. The prior is the supplied scalar law
$`P`$ restricted to `truncation` $`A`$, by default nonnegative.

## Derivation

1. Conditioning gives $`P(\beta\in B)=P(B\cap A)/P(A)`$.
   Pass `distribution`, `parameters` and `truncation` to BayesTools
   `prior()` and store the law separately from the branch mass.

## What must not change

The sign applies to the shift only. The bias-adjusted mean excludes it.

## Decisions

None recorded

## Checks

* `tests/testthat/test-prior-display.R`
* `tests/testthat/test-maths-selection.R`
