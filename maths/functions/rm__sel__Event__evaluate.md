<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Selected Gaussian likelihood with retained sampling errors

Shared by `Event::logpdf()` and `Event::proposal_logpdf()` for the augmented observation node.

| | |
| --- | --- |
| Function | `rm::sel::Event::evaluate()` in [src/selection_event.h](../../src/selection_event.h) |
| Refers to | [`rm::sel::Event::observed()`](rm__sel__Event__observed.md), [`rm::sel::Event::sampling_error()`](rm__sel__Event__sampling_error.md) |
| Referred to by | [`.selection_graph()`](dot-selection_graph.md), [`Selected::logDensity()`](Selected__logDensity.md), [`rm::sel::Event::observed()`](rm__sel__Event__observed.md), [`rm::sel::Event::proposal()`](rm__sel__Event__proposal.md), [`rm::sel::Event::sampling_error()`](rm__sel__Event__sampling_error.md), [`rm::sel::Gaussian::logpdf()`](rm__sel__Gaussian__logpdf.md), [`rm_eval_selection_proposal()`](rm_eval_selection_proposal.md) |
| Name also occurs in | `.average_line()`, `.average_rest()`, `.cluster_log_average()`, `.selection_error_integral()`, `.z_unit_rank()`, `update.brma()`, `src/jeffreys.h`, `src/mv_postfit.cpp`, `src/pair_profile.h`, `src/paired.cpp`, `src/rm_selection_batch.h`, `src/selection_event.h`, `src/selection_integrals.cpp`, `src/selection_jags.cpp`, `src/selection_types.h` |

## Model and estimand of the selected vector likelihood

Condition on parameters and retained random effects in $`m`$. Before
selection $`Y=m+e+u`$, where independent $`e\sim N(0,V)`$ and
$`u\sim N(0,K)`$ represent sampling error and integrated random effects.
Write $`S=V+K`$ and use the relative weight $`H`$ of [`Event::observed()`](rm__sel__Event__observed.md).

```math
Z(a,C)=E_{X\sim N(a,C)}[H(X)].
```

Integrating sampling variation gives density $`\varphi_S(y-m)H(y)/Z(m,S)`$.
Conditioning on it instead leaves its Gaussian law outside the normalizer.
The joint measure of outcome and error is then

```math
P_V(de)\,P_K(dy-m-e)\,H(y)/Z(m+e,K),
```

where $`P_C`$ denotes centered Gaussian measure, possibly singular.
The node returns a log factor at the supplied auxiliary normals.

## Derivation

**Step 1.** Factor the unselected joint law into $`\varphi_S(y-m)`$ and the
conditional law of $`e\mid y`$. [`Event::sampling_error()`](rm__sel__Event__sampling_error.md) generates
that law from `a.innov`. Its standard normal density is already in
the graph. Taking an expectation over these normals reproduces the
conditional integral without a further determinant.

**Step 2.** Use `g.logpdf` for the first factor and `location` for $`m+e`$.
The resulting factor on the log scale is

```math
\log\varphi_S(y-m)+\log H(y)-\log Z(m+e,K).
```

**Step 3.** If $`K_{ii}=0`$, the candidate equals the observed value, so reuse its
exact `forced_bin`. If any row varies, `normalize` uses `a.inner_cov`.
Otherwise $`Z=H(y)`$ cancels only for $`H(y)>0`$, but the code
returns the Gaussian log density even when both weights vanish.

## What must not change

Use total covariance for the Gaussian density. Keep the denominator
inside the expectation over retained errors. It must be positive
almost surely.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-selection.R`
* `tests/testthat/test-selection-cache.R`
* `tests/testthat/test-selection-grouped.R`
