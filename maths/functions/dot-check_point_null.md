<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Propriety under a point restriction

Checks whether fixing a parameter can remove information on heterogeneity.

| | |
| --- | --- |
| Function | `.check_point_null()` in [R/jeffreys.R](../../R/jeffreys.R) |
| Refers to | [`.improper_redundancy()`](dot-improper_redundancy.md) |
| Referred to by | [`.point_evidence()`](dot-point_evidence.md) |
| Name also occurs in | `.point_evidence()` |

## Model and estimand of the restricted prior check

For a linear null $`w^\top b=c`$ or an allocation or correlation
fixed to a point, check that the posterior under the restriction
can use the same improper prior convention as the fitted model.

## Derivation

**Step 1.** For singular `V`, call [`.improper_redundancy()`](dot-improper_redundancy.md) for bias targets
or those without `cases`. Only branches containing all restricted
IDs contribute. Stop here unless the SD has a Jeffreys prior.

**Step 2.** For a restriction on scale slopes, zero entries of $`w`$ whose
main prior is a point to obtain $`f`$. For $`f^\top f>0`$,
project each slope state onto the plane.

```math
b_0=b+f(c-w^\top b)/(f^\top f).
```

Since $`w^\top f=f^\top f`$, the restriction holds. Repeat
`.informs_tau()` at these slopes.

**Step 3.** For `rho` undo any affine share transformation by subtracting
`shift` and dividing by `slope`. Compare endpoint and interior
ranks. For other random targets check prior or projected bounds,
allowing zero for fields `rho`, `rho_total` and `correlation`.

## What must not change

Refuse rank-changing endpoints and unsupported boundary tests.
No posterior sample determines rank.

## Decisions

None recorded

## Checks

`tests/testthat/test-jeffreys.R` and `tests/testthat/test-redundant-estimates.R`.
