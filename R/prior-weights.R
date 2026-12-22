# A tail sum of Dirichlet probabilities has a beta marginal. The coefficient
# panel and the pointwise weight band use the same local-to-common bin map.
.prior_weight_components <- function(bias, local, conditional = FALSE) {
  if (!"selection" %in% bias$kind) .invalid("The model has no selection branch.")
  one <- local && length(bias$branches) == 1L
  cuts <- if (one) c(0, bias$branches[[1L]]$steps, 1) else bias$cuts
  keep <- if (conditional) which(bias$kind == "selection") else seq_along(bias$kind)
  mass <- bias$prior[keep] / sum(bias$prior[keep])
  rows <- lapply(seq_len(length(cuts) - 1L), function(i) {
    lapply(seq_along(keep), function(j) {
      k <- keep[j]
      branch <- bias$branches[[k]]
      bin <- if (branch$kind != "selection") 1L else if (one) i else bias$map[[k]][i]
      weights <- branch$weights
      law <- if (bin == 1L || weights$type == "fixed") {
        prior("point", list(if (bin == 1L) 1 else weights$omega[bin]))
      } else if (weights$type == "independent") {
        if (weights$scale == "log_omega") .mapped_prior(weights$prior, "exp") else weights$prior
      } else {
        alpha <- weights$alpha
        prior("beta", list(sum(alpha[bin:length(alpha)]), sum(alpha[seq_len(bin-1L)])))
      }
      .prior_component(law, mass[j])
    })
  })
  names(rows) <- sprintf("omega[%d]", seq_along(rows))
  attr(rows, "cuts") <- cuts
  rows
}

.weight_expectation <- function(law) {
  if (law$distribution == "point") return(law$lower)
  if (law$distribution == "beta" && law$lower == 0 && law$upper == 1) {
    return(law$parameters$alpha / (law$parameters$alpha + law$parameters$beta))
  }
  logged <- law$distribution == "mapped"
  base <- if (logged) law$law else law
  if (logged && base$distribution == "normal" && base$lower == -Inf && base$upper == Inf) {
    return(exp(base$parameters$mean + base$parameters$sd^2 / 2))
  }
  fun <- function(x) {
    log_weight <- if (logged) x else log(x)
    exp(log_weight + BayesTools::bt_log_density(base, x))
  }
  tryCatch(stats::integrate(fun, base$lower, base$upper, rel.tol = 1e-8)$value,
           error = function(e) .unsupported("A selection prior without a numerically finite mean"))
}

.prior_weights <- function(bias, local, conditional = FALSE) {
  components <- .prior_weight_components(bias, local, conditional)
  rows <- lapply(components, function(parts) {
    mass <- vapply(parts, function(p) p$mass, 0)
    laws <- lapply(parts, function(p) p$law)
    means <- vapply(laws, .weight_expectation, numeric(1))
    if (any(!is.finite(means))) .unsupported("Nonfinite expected selection weights")
    q <- function(p) {
      left <- 0
      right <- max(vapply(laws, function(law) {
        if (law$distribution == "mapped") exp(BayesTools::bt_quantile(law$law, p)) else
          BayesTools::bt_quantile(law, p)
      }, 0))
      if (!is.finite(right)) .unsupported("A nonrepresentable selection quantile")
      for (iteration in seq_len(65L)) {
        mid <- left + (right-left) / 2
        probability <- vapply(laws, function(law) {
          if (law$distribution == "mapped") BayesTools::bt_cdf(law$law, log(mid)) else
            BayesTools::bt_cdf(law, mid)
        }, 0)
        if (sum(mass * probability) >= p) right <- mid else left <- mid
      }
      right
    }
    c(low = q(.025), y = sum(mass * means), high = q(.975))
  })
  structure(list(cuts = attr(components, "cuts"), bins = do.call(rbind, unname(rows))), class = "bias_prior_band")
}
