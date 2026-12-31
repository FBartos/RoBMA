# Conditional means of the random effects at each posterior draw of the
# parameters. blup() and ranef() draw around them.
conditional_blup <- function(fit) .blup_draws(.analysis(fit))

conditional_ranef <- function(fit) {
  a <- .analysis(fit)
  if (!is.null(a$selection)) return(.fitted_selection(a, FALSE, decompose = TRUE))
  if (length(a$mv$blocks)) {
    return(.mv_random_shifts(a, sweep(-.location(a), 2L, a$y, "+"), .prediction_scales(a)))
  }
  fixed <- .blup_draws(a, component = "fixed")
  if (is.null(a$cluster)) return(list(estimate = conditional_blup(fit) - fixed))
  cluster <- .blup_draws(a, component = "cluster")
  list(cluster = cluster - fixed, estimate = conditional_blup(fit) - cluster)
}
