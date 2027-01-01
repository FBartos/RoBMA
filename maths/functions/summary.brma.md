<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Component and parameter summaries

Assembles evidence and parameter tables for a fitted analysis.

| | |
| --- | --- |
| Function | `summary.brma()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`.estimate_bt_table()`](dot-estimate_bt_table.md), [`.inclusion_row()`](dot-inclusion_row.md), [`.summary_blocks()`](dot-summary_blocks.md) |
| Referred to by | [`.estimate_bt_table()`](dot-estimate_bt_table.md), [`.summary_blocks()`](dot-summary_blocks.md) |
| Name also occurs in | none |

## Model and estimand of component inference

Each model component has prior mass $`\pi_A`$ and posterior mass
$`\Pr(A\mid y)`$. A bias alternative is the union of the branches
declared alternative. Parameter summaries use their own inclusion events.

## Derivation

1. Take gate masses from the fitted model and sum `prior` over
   mutually exclusive alternative bias branches. Pair each mass with
   the corresponding `events` column for [`.inclusion_row()`](dot-inclusion_row.md). Omit
   model-averaged intercept or heterogeneity rows fixed at zero
   across their declared branches.
2. Pass [`.summary_blocks()`](dot-summary_blocks.md) to [`.estimate_bt_table()`](dot-estimate_bt_table.md) for unconditional
   and requested conditional summaries. Use `.inclusion_bt_table()`
   to display evidence in the requested direction and units.

## What must not change

Keep evidence for the overall bias event separate from the posterior
of a slope given its mechanism.

## Decisions

None recorded

## Checks

* `tests/testthat/test-summary.R`
