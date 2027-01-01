<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Evidence across Gaussian inclusion states

Average with the declared prior gate probabilities.

| | |
| --- | --- |
| Function | `.log_evidence()` in [R/evidence.R](../../R/evidence.R) |
| Refers to | [`.gaussian_state_log_evidence()`](dot-gaussian_state_log_evidence.md), [`.new_analysis()`](dot-new_analysis.md) |
| Referred to by | [`add_marglik.brma()`](add_marglik.brma.md), [`logml.brma()`](logml.brma.md) |
| Name also occurs in | `add_marglik.brma()`, `logml.brma()` |

## Model and estimand of the model-averaged normalizing constant

For independent binary gates $`g_j`$ with prior probabilities
$`\pi_j`$ and state evidence $`Z_g=p(y\mid g)`$, the evidence is

```math
Z=\sum_g Z_g p_g,\qquad p_g=\prod_j\pi_j^{g_j}(1-\pi_j)^{1-g_j}.
```

## Derivation

1. Enumerate bit patterns for up to eight gates. For each pattern
   add the selected log probabilities to [`.gaussian_state_log_evidence()`](dot-gaussian_state_log_evidence.md).
2. With `terms` $`t_g=\log Z_g+\log p_g`$ and `peak` $`a=\max_g t_g`$,
   return $`\log Z=a+\log\sum_g\exp(t_g-a)`$.
3. The same masses imply $`P(g_j=1\mid y)=\sum_{g:g_j=1}e^{t_g}/Z`$.
   Dividing its odds by $`\pi_j/(1-\pi_j)`$ defines inclusion evidence
   for a nondegenerate gate. This function returns only log evidence.
   Posterior tables estimate inclusion from the fitted events in [`.new_analysis()`](dot-new_analysis.md).

## What must not change

Count each shared gate once, including states absent from the sample.
Posterior frequencies are not prior model weights.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-sampling-graph.R` and `tests/testthat/test-milestone6-product-bridge.R`
