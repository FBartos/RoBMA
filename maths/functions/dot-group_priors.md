<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# One prior declaration per formula term

Use the fitted basis of `.fixed_design()`, whose contrasts come from
`.assign_contrasts()`.

| | |
| --- | --- |
| Function | `.group_priors()` in [R/outcomes.R](../../R/outcomes.R) |
| Refers to | none |
| Referred to by | [`.factor_contrasts()`](dot-factor_contrasts.md), [`.scale_plan()`](dot-scale_plan.md) |
| Name also occurs in | `.resolve()`, `.scale_plan()` |

## Model and estimand of the grouped slope prior

For design columns $`X_t`$ of term $`t`$, the fitted contribution
is $`X_t\beta_t`$. Resolve a law for the full vector $`\beta_t`$
in this basis. A shared shrinkage group can span several such terms.

## Derivation

1. Exclude the intercept. Reserve explicit omissions with zero points
   before passing `design` and `declared` to `BayesTools::bt_expand_priors()`.
   Expansion refuses a prior that does not fit the contrasts of its term,
   such as a scalar normal law for a mean-difference factor. Collect the
   accepted laws by term, unchanged, and restore the omissions. Only the
   contrast of a group of the remaining terms is dropped, because its
   interactions can have those of other main effects.
2. On centered factor axes a joint spherical Student law has density
   proportional to $`(1+\|\beta_t\|^2/(\nu s^2))^{-(\nu+k)/2}`$
   for zero center, dimension $`k`$, scale $`s`$ and degrees of freedom
   $`\nu`$. `BayesTools::prior_factor()` with `"mt"` or `"mcauchy"`
   ($`\nu=1`$) uses one shared inverse-chi scale and requires zero
   location and no truncation. Preserve multipliers and inclusion weights.
3. One prior for all terms can be a factor prior. The coefficient of a numeric
   term then has its one-dimensional law, which is the same normal, Student
   or Cauchy law. Refuse a joint Student law for several numeric columns.

## What must not change

A joint Student law generally differs from a product of scalar Student laws.
Never convert a stated prior into another one.

## Decisions

`2027-01-01-contrasts-decide-the-prior-family`

## Checks

`tests/testthat/test-joint-priors.R` and `tests/testthat/test-restored-behaviour.R`
