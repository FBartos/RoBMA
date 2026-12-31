<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The selected JAGS observation block

`Event::logpdf()` scores the observed vector written by [`.selection_graph()`](dot-selection_graph.md).

| | |
| --- | --- |
| Function | `Selected::logDensity()` in [src/selection_jags.cpp](../../src/selection_jags.cpp) |
| Refers to | [`.selection_graph()`](dot-selection_graph.md), [`rm::sel::Event::evaluate()`](rm__sel__Event__evaluate.md), [`rm::sel::Event::observed()`](rm__sel__Event__observed.md), [`rm::sel::Event::sampling_error()`](rm__sel__Event__sampling_error.md) |
| Referred to by | [`rm_eval_selection_proposal()`](rm_eval_selection_proposal.md) |
| Name also occurs in | `src/mv_postfit.cpp`, `src/selection_jags.cpp` |

## Model and estimand of the selected JAGS observation block

Given parameters and retained effects, let $`Y=m+e+u`$ with independent
$`e\sim N(0,V)`$, $`u\sim N(0,K)`$ and $`S=V+K`$. Let $`H`$
multiply eligible row weights or the weights of the smallest p-values
in each publication group as in [`Event::observed()`](rm__sel__Event__observed.md). Write $`Z(a,C)=E_{N(a,C)}H(Y)`$.
With sampling integrated the density is $`\phi_S(y-m)H(y)/Z(m,S)`$.
With sampling retained, tilt the conditional law given $`e`$ by
$`H(y)/Z(m+e,K)`$ and keep the population law of $`e`$.
Return the log factor at `x` and the supplied graph coordinates.

## Derivation

**Step 1.** Factor the unselected joint law into the marginal of $`Y`$ and
$`e\mid y\sim N(VS^{-1}(y-m),V-VS^{-1}V)`$.

**Step 2.** In `drmconditioned`, [`Event::sampling_error()`](rm__sel__Event__sampling_error.md) transforms independent
graph innovations into $`e_0,u_0`$ with covariances $`V,K`$.
Gaussian regression then gives the conditional error

```math
e=e_0+VS^{-1}(y-m-e_0-u_0).
```

Their normal priors already enter the graph. [`Event::evaluate()`](rm__sel__Event__evaluate.md)
fixes candidates with $`K_{ii}=0`$ at $`y_i`$ and reuses their
eligible bins. If all rows are fixed, positive weights cancel and
the node returns the Gaussian log density.

**Step 3.** Use $`(a,C)=(m+e,K)`$ for retained sampling. With sampling integrated,
`drmselected` uses $`(m,S)`$ via a cached rank-one, nested or dense
calculation. The log factor is

```math
-\tfrac12[n\log(2\pi)+\log|S|+(y-m)^\top S^{-1}(y-m)]+\log H(y)-\log Z(a,C).
```

## What must not change

Exempt rows stay in the Gaussian. Best uses rank even for nonmonotone weights.
Keep the reciprocal normalizer inside the expectation.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-grouped.R`
* `tests/testthat/test-maths-selection.R`
