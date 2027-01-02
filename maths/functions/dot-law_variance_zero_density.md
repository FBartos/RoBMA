<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Right limit of a variance density

| | |
| --- | --- |
| Function | `.law_variance_zero_density()` in [R/scalar-evaluate.R](../../R/scalar-evaluate.R) |
| Refers to | none |
| Referred to by | [`.scalar_plan()`](dot-scalar_plan.md), [`.scalar_prior()`](dot-scalar_prior.md), [`.split_zero_density()`](dot-split_zero_density.md) |
| Name also occurs in | `.converted_parts()`, `.multi_split_zero_density()`, `.scalar_plan()`, `.scalar_prior()`, `.split_zero_density()`, `.square_zero_density()` |

## Model and estimand of the variance ordinate at zero

For nonnegative $`T`$ with density $`f(t)\sim Ct^{a-1}`$,
return the continuous density of $`V=(sT)^2`$ at zero from above,
where `scale` $`s>0`$.

## Derivation

For $`v>0`$ the inverse is $`\sqrt v/s`$, so

```math
f_V(v)=\frac{f(\sqrt v/s)}{2s\sqrt v}\sim\frac{C}{2s^a}v^{a/2-1}.
```

`BayesTools::bt_zero_order()` below two gives infinity and above two gives
zero. At two, `slope` approximates $`C`$ by
$`f(\epsilon)/\epsilon`$ with $`\epsilon=\min(10^{-8},10^{-4}h)`$
for upper bound $`h`$, using `BayesTools::bt_log_density()`. The density of a
coordinate of a divided total averages over simulated multiples, which do not
resolve this $`\epsilon`$. Use its 1% quantile there, also if the order of a
simulated multiple is not known. One plus the slope of $`\log f(t)`$ in
$`\log t`$ from there to the 5% quantile gives the order within the range of a
plot. An order below 1.25, or one that doubles do not resolve, counts as a pole and an
order above 2.75 as a limit of zero. Two factors of
order two give a density that grows with $`\log(1/v)`$, for which the value is finite
too. It is for displays only, since tests refuse a coordinate of a divided total at zero.

## What must not change

Use the one-sided limit before evaluating the singular derivative.

## Decisions

None recorded

## Checks

`maths/checks/density-m10-variance.wl` and `tests/testthat/test-maths-scalar-tests.R`.
