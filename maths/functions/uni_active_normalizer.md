<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The active step normalizer

Integrates the changing steps of a single publication weight function.

| | |
| --- | --- |
| Function | `uni_active_normalizer()` in [src/selection_jags.cpp](../../src/selection_jags.cpp) |
| Refers to | [`UniSelected::logDensity()`](UniSelected__logDensity.md) |
| Referred to by | [`UniSelected::logDensity()`](UniSelected__logDensity.md) |
| Name also occurs in | `src/selection_jags.cpp` |

## Model and estimand of the active step normalizer

For the oriented outcome $`X\sim N(\mathrm{loc},1/\mathrm{prec})`$
and step weights `aw` ordered from high to low outcome, return
$`Z=E[w(X)]`$ for [`UniSelected::logDensity()`](UniSelected__logDensity.md).

## Derivation

**Step 1.** Equal neighbors merge. For descending active cuts `act` set
$`z_j=(\mathrm{se}\,c_j-\mathrm{loc})\sqrt{\mathrm{prec}}`$,
$`z_0=+\infty`$, $`z_{K+1}=-\infty`$.

**Step 2.** Standardization cancels the normal scale in the integral. The result is

```math
Z=\sum_{j=0}^K \mathrm{aw}_j[\Phi(z_j)-\Phi(z_{j+1})].
```

**Step 3.** Subtract survival probabilities `sf` in the right tail. At one cut
take the lesser weight plus the difference times the probability of
the heavier side. With no cuts return the common weight.

## What must not change

The cutoff uses the sampling SE even when the candidate variance includes heterogeneity.

## Decisions

None recorded

## Checks

* `tests/testthat/test-mv-fastpaths.R`
