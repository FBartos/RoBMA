<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Deleting sampling errors from a publication event

Computes one event contribution to [`.selection_cluster_score()`](dot-selection_cluster_score.md).

| | |
| --- | --- |
| Function | `.cluster_sampling_score()` in [R/selection-cluster.R](../../R/selection-cluster.R) |
| Refers to | [`.selection_cluster_score()`](dot-selection_cluster_score.md) |
| Referred to by | [`.selection_cluster_score()`](dot-selection_cluster_score.md) |
| Name also occurs in | `.selection_cluster_score()` |

## Model and estimand of a sampling-conditioned cluster contribution

Fix the declared random context and retained outcomes and errors. On the
deleted rows write $`Y=\mu+e+u`$, where $`e\sim N(0,S^2)`$ and
$`u\sim N(0,G)`$ are independent and $`S=\mathrm{diag}(\mathrm{se})`$.
Integrated effects in different clusters are independent. At fixed errors
tilt the full Gaussian event by $`W/A(e)`$, where $`A(e)`$ averages
the reporting weight over all integrated effects, including those outside
the cluster. Write $`w(y)`$ for the weight with outside outcomes fixed
and constant factors removed. The target is the joint log density of
the deleted outcomes under this event, integrating their errors.

## Derivation

**Step 1.** Given the deleted errors the remaining kernel is
$`w(y)dP_{\mu+e+u}(y)/A(e)`$. Its mass is $`B(e)/A(e)`$ with
$`B(e)=E_u w(\mu+e+u)`$. Integrating the numerator by conditioning
the Gaussian base on $`Y=y`$ gives, with $`M=S^2+G`$,

```math
\ell=\log\phi_M(y-\mu)+\log w(y)+\log E[1/A(e)|Y=y]-\log E_e[B(e)/A(e)].
```

These terms give `log_kernel`, `numerator` and the subtracted `denominator`.
For a whole event $`B=A`$. For a partial best event only $`B`$
uses the observed outside rank cap.

**Step 2.** `.cluster_observed_kernel()` uses $`M=U^\top U`$ and solves
$`U^\top z=y-\mu`$. For $`k`$ rows the log density including
the change of variables is

```math
-\tfrac12[k\log(2\pi)+z^\top z]-\sum_j\log U_{jj}.
```

Add log weights of eligible bins, taking only the lowest rank per
publication for best selection.

**Step 3.** For `.cluster_error_law()` diagonalize
$`S^{-1}GS^{-1}=Q\Lambda Q^\top`$. Each rotated standardized
residual is the sum of independent normals of variances 1 and
$`\lambda_j`$. Regression of the error on this sum has slope
$`1/(1+\lambda_j)`$ and residual variance
$`f_j=\lambda_j/(1+\lambda_j)`$. With $`F=\mathrm{diag}(f)`$
and standard normal $`Z`$, `location` plus `loading` times $`Z`$ is

```math
(\mu+e)\mid y\ \sim\ y-SQFQ^\top S^{-1}(y-\mu)+SQF^{1/2}Z.
```

Omit zero columns. Average the reciprocal full mass at these locations.

**Step 4.** For the denominator use fresh errors $`e=SZ`$. Split at and around
each threshold in standard error units. Integrate the scalar ratio
against $`\phi`$. For pairs use product quadrature in probabilities
$`p=\Phi(z)`$ so $`dp=\phi(z)dz`$.

**Step 5.** `.cluster_log_average()` sums positive terms on a common log scale.
It can use Hermite rules in low dimension or shifted Halton uniforms
mapped through $`\Phi^{-1}`$. For the latter in `.cluster_prior_average()`,
map each proposal interval linearly onto its probability interval.
The log Jacobian `adjustment` is $`\sum_j\log(\Delta p_j/\Delta u_j)`$.
Check variation across shifts and, when available, successive estimates.

## What must not change

Use distinct error laws for numerator and denominator. Keep exempt rows
in the Gaussian density. An observed winner outside the cluster does
not fix a winner in the full normalizer.

## Decisions

None recorded

## Checks

`maths/checks/selection-conditioning.wl`, `tests/testthat/test-cluster.R` and `tests/testthat/test-maths-reconstruction.R`.
