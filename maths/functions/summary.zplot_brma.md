<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Discovery and missing-count summaries

Converts the reference statistics of [`as_zplot.brma()`](as_zplot.brma.md) to posterior summaries.

| | |
| --- | --- |
| Function | `summary.zplot_brma()` in [R/zplot.R](../../R/zplot.R) |
| Refers to | [`as_zplot.brma()`](as_zplot.brma.md) |
| Referred to by | [`as_zplot.brma()`](as_zplot.brma.md) |
| Name also occurs in | none |

## Model and estimand of the Soric diagnostic

Let $`D`$ be discovery probability, $`\alpha=2\Phi(-t)`$ the null
discovery rate and $`N`$ the observed count. The Soric bound assigns
all nondiscoveries to nulls. The missing count compares
the number of conducted estimates at unit reference-bin reporting with $`N`$.

## Derivation

1. A null fraction $`\pi_0`$ contributes $`\pi_0(1-\alpha)`$ to
   nondiscoveries, at most $`1-D`$. Multiplying its upper bound by
   $`\alpha/D`$ gives `fdr` $`=\alpha(1-D)/[(1-\alpha)D]`$.
2. For mean extrapolation mass $`w`$ the excess is $`Nw-N`$.
   Pass these draw-wise columns with `edr` and `probs` to
   `BayesTools::bt_summary()` for means, SDs and quantiles.

## What must not change

The missing count rests on the convention that estimates in the reference bin are always published.
Omit it at conditional depths of selection models.

## Decisions

`2026-12-31-zplot-describes-conducted-studies`

## Checks

* `tests/testthat/test-zplot.R`
* `tests/testthat/test-zplot-conditioning.R`
