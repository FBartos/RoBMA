<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Batched Gaussian importance contributions

Vectorized product paths for [`Event::dense()`](rm__sel__Event__dense.md) and [`Event::proposal_dense()`](rm__sel__Event__proposal_dense.md).

| | |
| --- | --- |
| Function | `rm::sel::paths::sum()` in [src/selection_paths.h](../../src/selection_paths.h) |
| Refers to | [`rm::sel::Event::dense()`](rm__sel__Event__dense.md), [`rm::sel::Event::mixture()`](rm__sel__Event__mixture.md), [`rm::sel::Event::proposal_dense()`](rm__sel__Event__proposal_dense.md), [`rm::sel::Event::sequence()`](rm__sel__Event__sequence.md) |
| Referred to by | [`rm::sel::Event::dense()`](rm__sel__Event__dense.md), [`rm::sel::Event::mixture()`](rm__sel__Event__mixture.md), [`rm::sel::Event::proposal_dense()`](rm__sel__Event__proposal_dense.md) |
| Name also occurs in | `.allocated_density()`, `.allocation_prior_cases()`, `.allocation_share()`, `.average_resolved()`, `.beta_product_approx_u_knots()`, `.beta_product_interval_mass()`, `.beta_product_interval_mass_adaptive()`, `.beta_product_probability()`, `.beta_product_scale_density()`, `.beta_product_scale_upper_density()`, `.bias_branch_spec()`, `.bias_code()`, `.bias_model_jumps()`, `.bias_plan()`, `.bias_prior_curve()`, `.block_diagonal()`, `.block_target()`, `.bt_linear_curve_range()`, `.bt_linear_prior_parts()`, `.canonical_component_map()`, `.chart_hist()`, `.chart_quantile()`, `.check_improper()`, `.check_point_null()`, `.cluster_log_average()`, `.cluster_observed_kernel()`, `.cluster_prior_average()`, `.component_scale_components()`, `.condition_one()`, `.conducted_growth()`, `.constraint_rank()`, `.converted_parts()`, `.correction_rates()`, `.covariance_graph()`, `.covratio_values()`, `.deep_probability()`, `.density_panel()`, `.derived_values()`, `.dirichlet_margin()`, `.estimate_bt_table()`, `.estimate_result()`, `.forest_mixture()`, `.fraction_density()`, `.gaussian_evidence()`, `.gaussian_state_log_evidence()`, `.gls_geometry()`, `.grouped_context()`, `.grouped_graph()`, `.heterogeneity_table()`, `.improper_redundancy()`, `.improper_state()`, `.inclusion_row()`, `.independent_share()`, `.indicator_movement()`, `.indicator_traces()`, `.integrated_values()`, `.jeffreys_rank()`, `.law_positive_prob()`, `.least_published()`, `.linear_prior()`, `.log_evidence()`, `.log_total()`, `.logsumexp_w()`, `.marginal_plan_q()`, `.merge_ordinate_plans()`, `.midpoint()`, `.midpoint_integral()`, `.midpoint_rule()`, `.mixture_terms()`, `.multi_split_zero_density()`, `.mv_plan()`, `.new_brma_samples()`, `.normal_scores()`, `.ordered_2val_endpoint_corners()`, `.ordered_2val_target_t_nodes()`, `.ordered_3val_endpoint_corners()`, `.ordered_inv_t_nodes()`, `.ordered_joint_tu_plan()`, `.ordered_joint_uv_zero_plan()`, `.ordered_joint_wu_zero_eval()`, `.ordered_share_chart_plan()`, `.ordered_shared_zero_log_ratio()`, `.ordered_special_point_groups()`, `.ordered_subset_rel_shares()`, `.ordinate_plan()`, `.pair_profile()`, `.plot_selector()`, `.point_evidence()`, `.point_masses()`, `.posterior_density()`, `.posterior_direction()`, `.prediction()`, `.prediction_covariance()`, `.prediction_group()`, `.prior_density_parts()`, `.prior_partition_masses()`, `.prior_quantiles_of()`, `.prior_request()`, `.prior_weight_components()`, `.prior_weights()`, `.product_proposal()`, `.project_event()`, `.project_shrinkage()`, `.projected_cases()`, `.projected_labels()`, `.publication_anchor()`, `.publication_product()`, `.publication_tilt()`, `.publication_tilt_nested()`, `.random_name()`, `.random_prior()`, `.rank_one_solve()`, `.reconstruct_selection()`, `.reference_variance()`, `.resolve()`, `.sampler_groups()`, `.scalar_branch_kind()`, `.scalar_plan()`, `.scalar_prior()`, `.scalar_probability()`, `.scalar_quantity()`, `.scale_curve()`, `.scale_prior()`, `.scale_shift_law_prob()`, `.selection_error_integral()`, `.selection_gates()`, `.selection_plan()`, `.selection_propriety()`, `.selection_step()`, `.share_target()`, `.split_variance()`, `.studentized()`, `.term_cells()`, `.unequal_effects()`, `.validate_panel()`, `.validate_prior_panel()`, `.validate_zchart()`, `.vif_plan()`, `.z_bin()`, `.z_design()`, `.z_unit_rank()`, `estimate_unit_information_sd()`, `influence.brma()`, `post_prob.brma()`, `selection_sampler_info()`, `summary.brma()`, `summary_models.RoBMA()`, `vif.brma()`, `src/jeffreys.h`, `src/mv_postfit.cpp`, `src/pair_profile.h`, `src/paired.cpp`, `src/projection.h`, `src/rm_selection_batch.h`, `src/selection_event.h`, `src/selection_exchange.h`, `src/selection_integrals.cpp`, `src/selection_jags.cpp`, `src/selection_paths.h`, `src/selection_repeat.h`, `src/tiled_matrix.h` |

## Model and estimand of a block of tilted paths

For $`X=m+Lz`$ in the selection direction with independent standard
normal innovations, the product normalizer is $`E[\prod_i w(X_i)]`$.
At 64 supplied uniform vectors sum the contributions of [`Event::mixture()`](rm__sel__Event__mixture.md)
before averaging over points.

## Derivation

**Step 1.** `at` stores the prefix mean divided by the conditional SD $`L_{ii}`$.
Subtract it and the proposal shift from the scaled cuts.
`masses` differences normal tails to get bin probabilities and their
weighted sum $`T_{ic}`$. `upper` approximates $`\Phi(-x)`$
for nonnegative $`x`$ by a polynomial in $`(x-4)/(x+4)`$
times $`\exp(-x^2/2)`$, with argument capped at 37.

**Step 2.** Use the descending-bin inverse in [`Event::sequence()`](rm__sel__Event__sequence.md). `quantile`
approximates $`\Phi^{-1}(p)`$ by central and tail rational functions
in $`0.180625-(p-1/2)^2`$ and
$`\sqrt{-\log\min(p,1-p)}-1.6`$, respectively. Exempt innovations
use ordinary normal quantiles. The final row is integrated.

**Step 3.** For each realized prefix, `linear` accumulates shifted Gaussian
log ratios, `product` multiplies row totals, and `value` is the last
row total (one if exempt). Sum over paths and originating centers

```math
\sum_{k,a}\frac{\mathrm{value}_{ka}}{\sum_c\exp(\mathrm{linear}_{kac})/\mathrm{product}_{kac}}.
```

`exponential` reduces the argument by multiples of $`\log 2`$
before Taylor expansion. `logarithm` uses $`x=2^k m`$ and
$`\log m=2\operatorname{atanh}((m-1)/(m+1))`$.

## What must not change

The caller divides by the point count once. Flag unsupported quantiles or unsafe products so the caller can retry scalar paths.

## Decisions

None recorded

## Checks

* `tests/testthat/test-parity-review.R`
* `tests/testthat/test-maths-selection.R`
