<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian density with one common factor

Used by `Event::logpdf()` for a diagonal covariance plus one outer product.

| | |
| --- | --- |
| Function | `rm::sel::Event::r1_logpdf()` in [src/selection_event.h](../../src/selection_event.h) |
| Refers to | none |
| Referred to by | [`rm::sel::Event::full_factor()`](rm__sel__Event__full_factor.md) |
| Name also occurs in | `src/selection_event.h`, `src/selection_integrals.cpp` |

## Model and estimand of the one-factor Gaussian density

Given independent standard normals $`Z,\epsilon_1,\ldots,\epsilon_n`$,
let $`Y_i=\mu_i+l_i Z+d_i\epsilon_i`$, with $`d_i>0`$. Before selection,
the target is the log of the joint density

```math
\int\varphi(z)\prod_i d_i^{-1}\varphi((y_i-\mu_i-l_i z)/d_i)\,dz.
```

## Derivation

**Step 1.** With $`r_i=y_i-\mu_i`$, collect `s_ll` and `s_lr` to form

```math
D=1+\sum_i l_i^2/d_i^2,\qquad c=\frac{\sum_i l_i r_i/d_i^2}{D}.
```

**Step 2.** Complete the square in the exponent. The cross term vanishes at `c`.

```math
z^2+\sum_i(r_i-l_i z)^2/d_i^2=D(z-c)^2+c^2+\sum_i(r_i-l_i c)^2/d_i^2.
```

**Step 3.** The last two terms are `quad`. Integrating the first exponential gives
$`\sqrt{2\pi/D}`$, hence `logdet` and the result

```math
-\tfrac12[n\log(2\pi)+2\sum_i\log d_i+\log D+\mathrm{quad}].
```

## What must not change

Include the factor prior penalty and all rows, even those exempt from publication bias.

## Decisions

None recorded

## Checks

* `maths/checks/selection-identities.wl`
* `tests/testthat/test-maths-selection.R`
