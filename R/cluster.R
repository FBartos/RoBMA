# Each cluster contributes a product conditional on one new standard Normal
# deviate. All its members share that deviate even when the row SDs differ.
# Across clusters each univariate integral is independent. A column per
# cluster lets a single native call evaluate every pair at a given node.
.new_cluster_scores <- function(a) {
  group <- a$cluster
  accumulate <- function(x) t(rowsum(t(x), group, reorder = FALSE))
  tau <- .tau_draws(a)
  within <- .within(a, a$draws, tau)
  between <- tau * sqrt(.between_share(a, a$draws))
  mu <- .observed_location(a, .location(a))
  # A Gaussian working model only chooses integration locations. In
  # particular, descriptive count corrections never enter the likelihood.
  variance <- sweep(within^2, 2L, a$se^2, "+")
  loading <- sweep(between / variance, 2L, .case_power(a), "*")
  precision <- 1 + accumulate(loading * between)
  mode <- accumulate(loading * sweep(-mu, 2L, a$y, "+")) / precision
  width <- 1 / sqrt(precision)
  score <- function(z) {
    location <- mu + between * z[, group, drop = FALSE]
    rows <- if (a$family == "normal") .normal_conditional(a, a$draws, location, within) else
      .pair_marginal(a, location, within)
    accumulate(rows) + stats::dnorm(z, log = TRUE)
  }
  integrate <- function(rule) {
    value <- NULL
    for (i in seq_len(nrow(rule))) {
      z <- mode + width * rule[i, 1L]
      next_value <- score(z) + rule[i, 2L]
      if (is.null(value)) value <- next_value else {
        value <- pmax(value, next_value) + log1p(exp(-abs(value - next_value)))
      }
    }
    value + log(width)
  }
  last <- NULL
  for (rule in .paired_rules[-1L]) {
    current <- integrate(rule)
    if (!is.null(last)) {
      delta <- abs(current - last)
      if (all(is.finite(delta) & delta <= 1e-5)) return(unname(current))
    }
    last <- current
  }
  bad <- which(!is.finite(delta) | delta > 1e-5, arr.ind = TRUE)[1L, ]
  stop(errorCondition(sprintf("Cluster integration did not converge for cluster %d, draw %d.",
                              bad[2L], bad[1L]), class = "RoBMA_cluster_integration_error", call = NULL))
}
