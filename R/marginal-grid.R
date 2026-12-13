#' Original predictor settings and draws of a marginal term
#'
#' @param object A marginal means result.
#' @param parameter A predictor or interaction term such as `"alloc:ablat"`.
#' @md
#' @return A list with `data` (one row per setting on the original predictor
#'   scale) and `draws` (the corresponding joint, unconditional draws on the
#'   analysis effect scale, one column per setting).
#' @export
marginal_grid <- function(object, parameter) {
  if (!inherits(object, "marginal_means.brma")) {
    stop("Supply a RoBMA marginal means result.", call. = FALSE)
  }
  source <- object[["source_object"]]
  .require_analysis(object)
  selected <- .marginal_means_select_parameter(object, parameter)
  levels <- object[["inference"]][["averaged"]][[selected$parameter]]
  grid <- attr(levels, "level_at", exact = TRUE)
  if (!is.data.frame(grid) || !is.list(levels) || nrow(grid) != length(levels) ||
      !identical(names(levels), attr(levels, "level_names", exact = TRUE))) {
    stop(errorCondition("A complete predictor grid is required for this term.",
                        class = "RoBMA_grid_unavailable", call = NULL))
  }
  result <- BayesTools::bt_marginal_grid(source[["fit"]], levels)
  rownames(result$data) <- names(levels)
  result
}
