# A main effect may shift when its interaction contains a standardized
# predictor. Inspect the coefficient map for all the selected dependencies.
.density_original_basis <- function(object, entry, targets, standardized, posterior) {

  if (standardized || identical(entry[["component"]], "random")) return(FALSE)
  formula <- entry[["formula_parameter"]]
  scales <- attr(object[["fit"]], "formula_scale", exact = TRUE)
  if (posterior && is.null(entry[["parent_parameter"]])) {
    # The posterior plot reports one predictor scale for all formulas, even
    # when only a quantity outside the affected formula (e.g. tau) is drawn.
    for (other in setdiff(names(scales), formula)) {
      if (length(scales[[other]])) BayesTools::JAGS_formula_coefficient_transform(object[["fit"]], other)
    }
  }
  # A factor-cell map can transform its fitted coordinates even when no
  # predictor needs standardization. Check that map before using raw draws.
  cell <- posterior && !is.null(entry[["parent_parameter"]])
  if (is.null(formula) || is.na(formula) || (!cell && !length(scales[[formula]]))) return(FALSE)
  map <- BayesTools::JAGS_formula_coefficient_transform(object[["fit"]], formula)$targets
  dependencies <- unique(unlist(lapply(targets$selections, function(sel) {
    sel$quantities$extraction_key[[1L]]$dependencies
  }), use.names = FALSE))
  rows <- match(dependencies, map$target)
  if (anyNA(rows)) .density_target_unavailable("The coefficient map does not cover this term.")
  any(map$map_type[rows] != "identity")
}

.density_original_layers <- function(object, entry, targets, owner, conditional, prior,
                                      transformation, method, control, prior_range) {

  fit <- object[["fit"]]
  if (!is.null(targets$levels) || !is.null(entry[["parent_parameter"]])) {
    .density_target_unavailable("An original-scale factor interaction requires a joint level projection.")
  }
  projection <- BayesTools::bt_coefficients(fit, owner, conditional = if (conditional) owner,
                                            transform_scaled = TRUE)
  leaf <- BayesTools::marginal_posterior(projection, owner, prior_samples = TRUE, use_formula = FALSE)
  sel <- targets$selections[[1L]]
  q <- sel$quantities
  if (!is.numeric(leaf) || !identical(BayesTools::posterior_metadata(leaf, "quantities")$quantity_id,
                                      q$quantity_id)) {
    .density_target_unavailable("The projected coordinate and requested quantity do not agree.")
  }
  estimate <- if (.density_method_uses_precomputed(method)) {
    spec <- .plot_brma_formula_parameter_spec(object, owner, entry, FALSE)
    .density_estimated_curve(object, sel, if (conditional) owner, method, control, spec,
                             diagnostic_parameter = entry[["parameter"]])
  }
  post <- .density_projected_curve(leaf, as.numeric(leaf), nrow(coda::as.mcmc(fit)), transformation,
                                    estimate$density, estimate$warning, reflect = TRUE,
                                    estimated_atoms = estimate$atoms)
  prior_curve <- if (prior) {
    BayesTools::posterior_formula_measure_check(leaf, "prior_density")
    .density_prior_law_curve(BayesTools::posterior_metadata(leaf, "prior_density"), transformation, prior_range)
  }
  list(list(id = q$quantity_id, name = q$canonical_name, scale = "original",
            posterior = post, prior = prior_curve))
}
