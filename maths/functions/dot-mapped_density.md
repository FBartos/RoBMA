<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Density under a monotone prior transformation

Applies analytic transformations to the continuous components used by [`.prior_density_parts()`](dot-prior_density_parts.md).

| | |
| --- | --- |
| Function | `.mapped_density()` in [R/prior-projection.R](../../R/prior-projection.R) |
| Refers to | [`.prior_density_parts()`](dot-prior_density_parts.md) |
| Referred to by | none |
| Name also occurs in | `.prior_pdf()` |

## Model and estimand of a mapped scalar

Let $`X`$ have the declared component law and $`Y=b+a g(X)`$
with nonzero `multiplier` $`a`$ and `offset` $`b`$. Use a nonnegative
source for the square and square root, and a positive source for the log.
The target is the law of $`Y`$ on the mapped support.

## Derivation

**Step 1.** Map both endpoints and sort. A point maps to a point of the same
mass. For a continuous law put $`u=(y-b)/a`$, $`h=g^{-1}`$.
The probability of an infinitesimal interval gives

```math
f_Y(y)=f_X(h(u))|h'(u)|/|a|.
```

**Step 2.** For identity, square root, exponential, log and square respectively
the `inverse` and `jacobian` pairs are

```math
(u,1),\quad (u^2,2u),\quad (\log u,1/u),\quad (e^u,e^u),\quad (\sqrt u,1/(2\sqrt u)).
```

`.prior_pdf()` dispatches to the component projection or exponentiates
`BayesTools::bt_log_density()` at the inverse argument.

**Step 3.** For $`f_X(x)\sim C x^{k-1}`$ as $`x\downarrow0`$, the square
has density asymptotic to $`(C/2)y^{k/2-1}`$. Thus a pole occurs
when $`k<2`$. For an allocated beta product use the stored
variance limit `zero_d2` before dividing by $`|a|`$.

## What must not change

Keep the absolute scale Jacobian and enforce the inverse domain.
A singular continuous density carries no atom by itself.

## Decisions

None recorded

## Checks

* `tests/testthat/test-explicit-sd.R`
* `tests/testthat/test-prior-display.R`
* `tests/testthat/test-maths-m5.R`
