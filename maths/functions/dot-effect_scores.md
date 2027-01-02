<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Averaging scores over the random effects of deleted estimates

[`log_lik.brma()`](log_lik.brma.md) uses these integrals for selection models without conditioned sampling errors and for counts with clusters.
[`.cluster_terms()`](dot-cluster_terms.md) and [`.mv_terms()`](dot-mv_terms.md) have closed forms without selection.

| | |
| --- | --- |
| Function | `.effect_scores()` in [R/cluster.R](../../R/cluster.R) |
| Refers to | [`.cluster_terms()`](dot-cluster_terms.md), [`.mv_terms()`](dot-mv_terms.md), [`.pair_marginal()`](dot-pair_marginal.md), [`log_lik.brma()`](log_lik.brma.md) |
| Referred to by | [`.pair_marginal()`](dot-pair_marginal.md), [`.sampling_scores()`](dot-sampling_scores.md), [`.selection_cluster_score()`](dot-selection_cluster_score.md), [`.selection_deletion()`](dot-selection_deletion.md), [`log_lik.brma()`](log_lik.brma.md) |
| Name also occurs in | `log_lik.brma()` |

## Model and estimand of scores averaged over random effects

Given global parameters $`\theta`$, let $`x\sim N(0,R)`$ be the sum of the retained random effects of each estimate. A source
$`s`$ with SDs $`r_{si}`$ and group kernels $`K_{sl}`$ with weights $`u_{sl}`$ contributes

```math
R_{ij}=\sum_s r_{si}r_{sj}\sum_l u_{sl}K_{sl,ij}.
```

All other random effects are part of the row covariance $`G`$. Publication events $`e`$ are independent given $`x`$ and
have the likelihood

```math
L_e(x)=N(y_e;m_e+x_e,G_e)\,h_e(y_e)/E[h_e(Y_e)\mid x].
```

An event of one estimate has its weight $`w_i`$ as a power. For counts $`L_i`$ is [`.pair_marginal()`](dot-pair_marginal.md). Deleting the set $`D`$
has the score

```math
\log p(y_D\mid y_{-D},\theta,c)=\log\int\varphi(z)\prod_e L_e\,dz-\log\int\varphi(z)\prod_e L_{e,-D}\,dz,
```

where $`L_{e,-D}=L_e/p_e(y_{D\cap e}\mid y_{e\setminus D},x)`$ is the likelihood of the other estimates of the event. The
integral is over the effects $`x_D`$ of the deleted estimates. The context $`c`$ is the part of the other effects that is
independent of $`x_D`$. It keeps its sampled value. It is empty if the effects of the deleted estimates determine
all other effects that enter the score, as with one random intercept whose levels do not share a publication event. With a random
intercept and slope the effects of two estimates with different values of the predictor do not determine each other.

## Derivation

**Step 1.** Write $`x=Au`$ with independent standard normal innovations $`u`$, which have sampled values. Row $`j`$ of source $`s`$ has the design $`H_{sj}`$ (group
and coefficient), the SD $`r_{sj}`$ and the root $`B_s`$ of the covariance of the coefficients, so that $`A_{sj}=r_{sj}H_{sj}B_s`$ (`.source_parts()`).
An orthonormal basis $`Q`$ of the rows $`A_D`$ gives $`z=Q^\top u`$ and $`x_D=M_Dz`$ with $`M=AQ`$. For every row $`j`$, $`x_j=M_jz+c_j`$,
and $`c=x-Mz`$ is independent of $`z`$. `.effect_directions()` evaluates $`z`$ at the sampled $`u`$, which needs no division by a small difference of effects.
The covariance $`R_{DD}=A_DA_D^\top`$ and the rows $`A_D`$ lose a small contrast between two deleted rows by rounding. Therefore `C_rm_effect_basis` finds the
independent rows from the design $`H_D`$ times the ratios of the SDs of the sources. Predictors such as .1 or standardized ones have rounding errors, which
`BayesTools::bt_design_rounding()` bounds. It eliminates with the largest remaining entry as the pivot and these bounds of each entry, and only an entry within its bound is zero (`bt::echelon_rows()` in BayesTools).
A contrast of deleted rows that is below the rounding error of the stored predictors is therefore zero, for example the cubic trend over half an hour if time is standardized over ten years. LOO has the same value with
and without such a direction (step 2), and WAIC does not.
The remaining rows are far from dependent, and their products with $`B_s`$ are made orthonormal at each draw.
A single estimate needs one direction, $`M_j=R_{ji}/\sqrt{R_{ii}}`$.

**Step 2.** The sampled $`c`$ has its posterior distribution given all data. For every such context Bayes' formula gives

```math
E\left[\frac{1}{p(y_D\mid y_{-D},\theta,c)}\;\Big|\;y\right]=\frac{p(y_{-D})}{p(y)},
```

so that LOO does not depend on the choice of $`c`$. WAIC does. No effect of the deleted estimates enters $`c`$.

**Step 3.** Only events with a row whose effect depends on $`z`$ enter both integrals. The second integrand
is the first divided by the conditional density of the deleted rows, from `.event_part()`. It is the normal regression of
$`y_D`$ on the rest of the event, with the publication weights given the rest. For a best-result event the observed
ranks of the rest cap the candidate ranks (`.cluster_event_args()`).

**Step 4.** Publication given an estimate-level effect alone makes $`L_i`$ a function of this effect, and an estimate with weight
$`w_i`$ is $`w_i`$ estimates with separate effects. This effect is integrated within the row and the power applies to
the result, $`w_i\log E[L_i(X)]`$ (`C_rm_selected_repetitions`, $`w_i=1`$ within $`L_i`$).

**Step 5.** Effects $`a`$ that are equal for all deleted rows up to their SDs, and effects $`b`$ whose groups lie within $`D`$, give a
nested integral over at most one dimension each,

```math
\int\varphi(a)\prod_{k}\int\varphi(b_k)\prod_{e\subset D_k}L_e\,db_k\,da,
```

with independent subsets $`D_k`$. Its context $`c`$ is the part of the effects of other estimates that is independent of $`a_D`$, and
$`b`$ has its distribution in the population. This differs from the context of step 1 if other groups share a part of $`a`$. Other sets,
also of crossed effects, use a joint integral over all dimensions of $`x_D`$, `.joint_score()`. This choice depends only on the sources with a
positive variance at a draw, `.active_sources()`, and never on the other draws.

**Step 6.** `BayesTools::bt_averaged_loglik()` places the nodes of each draw with a normal law. The normal part of the rows has the event covariance
$`G_e=CC^\top`$, which gives independent rows $`C^{-1}(y_e-m_e-M_ez)`$. With the deleted rows last in $`C`$, the first rows are the law of the
others. One dimension uses this law. For given weights the density of a whole event is an exponential family in its location, so that its logarithm is concave and has one peak. The density of the remaining
estimates of an event with $`m`$ deleted ones is a concave function plus at most $`m\log(\omega_{\max}/\omega_{\min})`$ (`.partial_gain()`), or twice as much with correlated errors in the event. The nodes stop where the
integrand is below $`e^{-20}`$ of its maximum, so that a separate peak farther outside is negligible unless the sum $`\Gamma`$ of these gains is large. Draws with $`\Gamma>10`$ search for separate peaks, and
those with several dimensions if $`\Gamma>0`$. Several dimensions add the publication weights by `BayesTools::bt_effect_law()` in
`.effect_sites()`: moving the location of row $`i`$ of an event by $`\delta`$ changes the normal part by $`g_i\delta-h_i\delta^2/2`$ with
$`g=C^{-\top}C^{-1}(y_e-m_e-x_e)`$ and $`h_i=(C^{-\top}C^{-1})_{ii}`$, and the rest of the change is the weights. Both integrals then have their own nodes, and one integral over one dimension has common nodes.
If only the best result of an event counts for its publication, $`1/E[h_e(Y_e)\mid x]`$ can be large only where all its estimates are nonsignificant. This region
can be rare and still hold a relevant part of the integral. For a set $`S`$ of events with several deleted estimates, `.unpublished_ratios()` replaces
their rows by $`\rho\log p_i(x)`$, where $`p_i(x)`$ is the probability that estimate $`i`$ falls in the interval of $`z`$ statistics with the smallest weight and
$`\rho=(\omega_{\max}/\omega_{\min}-1)/10`$, with a ratio of at most $`10^8`$. This is near zero in the region and decreases smoothly outside of it. Each set gives one more normal law: all sets of up to four events,
and of more events the single ones, the pairs and all together. These laws only place nodes, and the error is estimated in the same way.

**Step 7.** The effect given the other rows has a density proportional to $`\varphi(z)\prod_e L_{e,-D}`$. `.effect_moments()` averages the
predictive law of one new estimate over it: the logarithms of both tails, of $`\sqrt{1+m^2}\pm m`$ for the mean $`m`$, whose
difference is $`2m`$, and of the second moment.

**Step 8.** At draws with equal publication weights the events have normal laws given $`z`$, and `.normal_scores()` needs no nodes.
With the residual $`g_i-d_iz`$ and the variance $`V_i`$ of row $`i`$ given its event, and its power $`w_i`$, $`z`$ has
precision $`P=1+\sum_jw_jM_jd_j/V_j`$ and linear term $`b=\sum_jw_jM_jg_j/V_j`$ given all rows. Without row $`i`$ these are
$`P_i=P-w_id_i^2/V_i`$ and $`b_i=b-w_id_ig_i/V_i`$, and a new estimate has the law $`N(y_i-g_i+d_ib_i/P_i,\,V_i+d_i^2/P_i)`$.
The score is the logarithm of the mean of the density of $`y_i`$ to the power $`w_i`$ over this law of $`z`$.

## What must not change

A single node applies to all rows of a deleted set. The rest $`c`$ must stay independent of $`z`$: averaging an effect and
keeping a correlated one at its sampled value is not a score of a deletion. The number of effects must not decide which of them are averaged. The normalizer of an event refers to all of its
estimates, including the deleted ones. The weight is a power of the normalized likelihood. The predictive law of a new estimate
has no power.

## Decisions

`2027-01-01-loo-averages-over-effects`, `2026-12-31-weights-repeat-estimate-effects`

## Checks

* `tests/testthat/test-cluster.R`
* `tests/testthat/test-loo-effects.R`
* `tests/testthat/test-loo-units.R`
* `tests/testthat/test-loo-random-effects.R`
* `tests/testthat/test-selection-weights.R`
