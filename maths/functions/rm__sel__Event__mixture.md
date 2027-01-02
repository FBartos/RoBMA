<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Importance weight under a mixture of shifted proposals

Used for dense product events by [`Event::dense()`](rm__sel__Event__dense.md) and reproduced by [`paths::sum()`](rm__sel__paths__sum.md).

| | |
| --- | --- |
| Function | `rm::sel::Event::mixture()` in [src/selection_integrals.cpp](../../src/selection_integrals.cpp) |
| Refers to | [`rm::sel::Event::dense()`](rm__sel__Event__dense.md), [`rm::sel::Event::sequence()`](rm__sel__Event__sequence.md), [`rm::sel::paths::sum()`](rm__sel__paths__sum.md) |
| Referred to by | [`rm::sel::Event::dense()`](rm__sel__Event__dense.md), [`rm::sel::Event::shifts()`](rm__sel__Event__shifts.md), [`rm::sel::paths::sum()`](rm__sel__paths__sum.md) |
| Name also occurs in | `.axis_prior()`, `.estimate_result()`, `.scale_probability()`, `.z_unit_rank()`, `src/mv_postfit.cpp`, `src/selection_event.h`, `src/selection_exchange.h`, `src/selection_integrals.cpp`, `src/selection_paths.h` |

## Model and estimand of the shifted path integral

For $`X=s\mu+Lz`$, standard normal $`z`$ and product weight
$`H=\prod_i a_i(X_i)`$, estimate $`E[H]`$ using one path from
each of $`M`$ proposals with equal mixture probabilities.

## Derivation

**Step 1.** At each drawn coordinate $`i\in D`$, center $`c`$ replaces
$`\varphi(z_i)`$ by $`\varphi(z_i-c_i)`$ in [`Event::sequence()`](rm__sel__Event__sequence.md),
giving row total $`T_{ic}`$ at mean $`m_i+L_{ii}c_i`$.
The density ratio of shifted to standard normals is
$`\exp(c_i z_i-c_i^2/2)`$.

**Step 2.** Divide each proposal density by the common drawn target factors.
The log of what remains is `density`

```math
d_c(z)=\sum_{i\in D}[c_i(z_i-c_i/2)-\log T_{ic}].
```

Exempt rows have $`T_{ic}=1`$. Undrawn rows contribute the unshifted
factor $`B=\prod_{i\notin D}T_{i0}`$ including the last integral.

**Step 3.** Divide the target by the mixture density and average over one path
$`z^{(a)}`$ per center. The two factors of $`M`$ cancel, giving

```math
\sum_{a=1}^M\frac{B(z^{(a)})}{\sum_c \exp d_c(z^{(a)})}.
```

`product` holds $`\log B`$ and `total` the log denominator.

## What must not change

Evaluate every proposal at the same realized path in each denominator. Do not divide by the number of centers again.

## Decisions

None recorded

## Checks

* `tests/testthat/test-parity-review.R`
* `tests/testthat/test-maths-selection.R`
