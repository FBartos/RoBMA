<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Centers for sampling rare common bins

Constructs additional proposals for [`Event::mixture()`](rm__sel__Event__mixture.md).

| | |
| --- | --- |
| Function | `rm::sel::Event::shifts()` in [src/selection_integrals.cpp](../../src/selection_integrals.cpp) |
| Refers to | [`rm::sel::Event::mixture()`](rm__sel__Event__mixture.md) |
| Referred to by | none |
| Name also occurs in | `.cluster_designs()`, `.selection_propriety()`, `influence.brma()`, `ranef.brma()`, `src/selection_event.h`, `src/selection_integrals.cpp`, `src/selection_paths.h`, `src/selection_types.h` |

## Model and estimand of the shift construction

Under $`X=s\mu+Lz`$ with standard normal $`z`$, the mode of the
innovation density subject to all eligible rows falling in bin $`b`$
minimizes $`\|z\|^2/2`$ subject to $`l_i\le X_i\le h_i`$ in the
closure of that bin. Seek approximate proposal centers only.

## Derivation

**Step 1.** Write $`z=\sum_i\lambda_i L_i^\top`$ by stationarity. Remove
row $`i`$'s contribution to its mean to get `others` $`o_i`$.
The closest feasible update of that coordinate uses

```math
\lambda_i'=\frac{\min(\max(o_i,l_i),h_i)-o_i}{\|L_i\|^2}.
```

Add `step` $`=\lambda_i'-\lambda_i`$ times the row to `z` and sweep.

**Step 2.** For an exact nonzero projection $`z_*`$, the feasible set lies
beyond its supporting plane, of Gaussian tail mass $`\Phi(-\|z_*\|)`$.
Use this estimate times the common-bin weight to screen distant centers
against a median-uniform path. Discard near duplicates.

## What must not change

Keep the zero center. Approximate projections guide sampling only and supply no probability bound for accepting an integral.

## Decisions

None recorded

## Checks

* `tests/testthat/test-parity-review.R`
