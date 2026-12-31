<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Latent representation of known sampling error

Split the same sampling covariance between independent and shared errors.

| | |
| --- | --- |
| Function | `.sampling_factor()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`known_v_factor()`](known_v_factor.md) |
| Referred to by | [`.multivariate_graph()`](dot-multivariate_graph.md) |
| Name also occurs in | `.multivariate_graph()` |

## Model and estimand of the latent sampling loadings

Seek $`V=D+LL^\top`$ for the construction in [`known_v_factor()`](known_v_factor.md).

## Derivation

Use the supplied factor when available. Otherwise, for
$`V=Q\mathrm{diag}(\lambda)Q^\top`$, choose $`D=dI`$ with
$`d=\min_j\lambda_j/2`$ for positive definite `V` and zero for singular `V`.
Each positive remainder gives one `loading` column
$`Q_j\sqrt{\lambda_j-d}`$, whose outer product restores that direction.

## Decisions

None recorded

## Checks

`tests/testthat/test-mv-fastpaths.R`
