<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Constraints remaining after integration over effects

Separates equations that fix coefficients from those that give inverse powers of the SD.

| | |
| --- | --- |
| Function | `.improper_state()` in [R/request.R](../../R/request.R) |
| Refers to | none |
| Referred to by | [`.improper_redundancy()`](dot-improper_redundancy.md), [`.random_constraints()`](dot-random_constraints.md) |
| Name also occurs in | `.improper_redundancy()` |

## Model and estimand of the residual constraint rank

In one prior state, subtract fixed effects from the outcome to
obtain $`y_0`$. For varying design $`X_f`$ and random span
`random`, count independent sampling constraints that still have
zero residual after fitting $`N^\top X_f\beta_f=N^\top y_0`$.

## Derivation

1. Divide columns by their lengths `size` to form `A`. Append
   any linear null in these coordinates, dividing the equation
   by its normal length and appending a zero random row.
2. Write $`A=U_r D_r V_r^\top`$ for singular values above
   $`10^{-8}`$. The remaining left vectors `free` annihilate
   `A`. A residual in this space larger than $`10^{-9}`$ times
   the mean sampling SD rules out exact agreement in this screen.
3. Integrating a varying coefficient across a constrained direction
   contributes a width of order $`t`$, cancelling its inverse
   SD. Thus count only $`k=\mathrm{rank}(\mathrm{free}^\top \mathrm{random})`$ and compare with `constraints$order`.
4. Map $`V_r D_r^{-1}U_r^\top y`$ back through `size`, where
   `y` is the projected, augmented right side. A coordinate is
   determined if the matching diagonal of $`V_r V_r^\top`$
   is one. Check support under one joint prior state. The code
   tests `.positive_density()` against any law
   per coordinate, so it can combine incompatible choices for one term.

## What must not change

Unknown support and unresolved multipliers can prevent a conclusion.

## Decisions

None recorded

## Checks

`tests/testthat/test-redundant-estimates.R`.
