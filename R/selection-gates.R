# While the selection label stays fixed, propose the moderator gates with
# the coefficients and compensate through independent random intercepts.
# A correlated term left in the offset is held fixed in both directions.
.selection_gates <- function(spec, working) {
  if (!identical(spec$family, "normal") || !spec$has_mods || !.default_bias_set(spec)) return(NULL)
  g <- .average_location(spec)
  p <- length(g$ids)
  if (!p || p > 5L || !identical(g$group, seq_len(p))) return(NULL)
  sel <- spec$selection
  if (is.null(sel)) {
    if (!identical(working$predictor, "obsMean") || !identical(working$loading, "clusterLoadingScalar") ||
        !is.null(spec$weights)) return(NULL)
    groups <- list(working$membership)
    load <- working$loading
    innovations <- working$innovations
  } else {
    if (!identical(working$predictor, "selectedMean") || !identical(working[["prec"]], "prec[]") ||
        any(sel$best) || any(lengths(sel$partition) != 1L)) return(NULL)
    keep <- Filter(function(j) !is.null(sel$membership[[j]]), sel$retained)
    if (!length(keep)) return(NULL)
    groups <- unname(sel$membership[keep])
    load <- paste0("retScale", keep)
    ids <- spec$latent$indices[paste0("context", keep)]
    innovations <- paste0("auxiliary", unlist(ids, use.names = FALSE))
  }
  sizes <- vapply(groups, max, 0)
  if (any(lengths(groups) != length(spec$y)) || sum(sizes) != length(innovations)) return(NULL)
  labels <- which(spec$bias$kind == "selection")
  list(location = g, innovations = innovations, sizes = as.integer(sizes),
       membership = as.integer(unlist(groups)), loadings = load,
       mean = paste0(working$predictor, "[]"), precision = "prec[]",
       y = spec$y, se = spec$se, cuts = spec$model$data$cutoff, sign = as.numeric(spec$bias$sign),
       branch = "branch", labels = labels, weights = paste0("w[", labels, ",]"))
}
