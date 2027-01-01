<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Independent relative publication weights

Declares a common scalar prior for [`prior_weightfunction()`](prior_weightfunction.md).

| | |
| --- | --- |
| Function | `wf_independent()` in [R/bias.R](../../R/bias.R) |
| Refers to | [`.bias_code()`](dot-bias_code.md), [`prior_weightfunction()`](prior_weightfunction.md) |
| Referred to by | [`.prior_weight_components()`](dot-prior_weight_components.md), [`prior_weightfunction()`](prior_weightfunction.md) |
| Name also occurs in | `prior_weightfunction()` |

## Model and estimand of independent weights

Keep $`\omega_1=1`$. Draw independent $`X_j\sim P`$ for each
local bin $`j>1`$. Use $`\omega_j=X_j`$ on the nonnegative weight
scale or $`\omega_j=\exp X_j`$ on the log scale.

## Derivation

**Step 1.** Store `prior` and `scale`. [`.bias_code()`](dot-bias_code.md) samples on the declared
scale. For a continuous log law the inverse derivative gives

```math
f_\omega(w)=f_X(\log w)/w,\qquad w>0.
```

A point mass moves to its exponential with its probability unchanged.

## What must not change

Independence is between local bins. No ordering constraint is implied.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-selection.R`
* `tests/testthat/test-evidence.R`
