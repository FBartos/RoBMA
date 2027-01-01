<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Factor contrasts under declared formula parsing

| | |
| --- | --- |
| Function | `.resolve_contrasts()` in [R/outcomes.R](../../R/outcomes.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.fixed_design()`, `.resolve()` |

## Model and estimand of the declared factor basis

The contrast matrix fixes the design columns $`X_t`$ for term $`t`$.
Its coefficient prior induces a law on the contribution $`X_t\beta_t`$.
Alternative and null priors must use the same basis.

## Derivation

1. Start with a common coding or one per factor. A prior on a term with
   one factor sets that axis. Check both prior lists for conflicts.
   A shrinkage group sets the axes of its main effects, and those that
   have no main effect (`.group_members()`). If a group that names its
   terms or has no such axis states a contrast, its terms must have it. Names
   that are neither terms nor plain names of a group are refused
   (`.check_prior_names()`).
2. Interactions with several factors inherit their axes. A declared
   contrast must match at least one axis, and all axes for a regularized
   pool without a factor law.
3. `.assign_contrasts()` does this for both parsers. With R parsing an
   interaction sets no axis. `.fixed_design()` gives one outside of shrinkage
   groups the contrast of its own prior.
4. `.check_interactions()` compares the contrasts stated for the other
   interactions with the fitted ones. With R parsing these are the ones of the
   final design, where level indicators fit a treatment and an independent
   prior.

## Decisions

None recorded

## Checks

`tests/testthat/test-joint-priors.R` and `tests/testthat/test-model-resolution.R`
