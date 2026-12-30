# Bias mechanisms are mutually exclusive. Branch weights are prior model
# masses. Selection weights are conditional publication probabilities.
prior_none <- function(prior_weights = 1) {
  .mechanism("none", prior_weights)
}

.mechanism <- function(kind, mass, ...) {
  if (!.positive(mass)) .invalid("Supply a finite positive prior model weight.")
  structure(list(kind = kind, weight = mass, ...), class = "bias_mechanism")
}

prior_PET <- function(distribution, parameters, truncation = list(lower = 0, upper = Inf),
                      prior_weights = 1) {
  .mechanism("PET", prior_weights, law = prior(distribution, parameters, truncation))
}

prior_PEESE <- function(distribution, parameters, truncation = list(lower = 0, upper = Inf),
                        prior_weights = 1) {
  .mechanism("PEESE", prior_weights, law = prior(distribution, parameters, truncation))
}

wf_cumulative <- function(alpha = NULL) list(type = "cumulative", alpha = alpha)
wf_fixed <- function(omega) list(type = "fixed", omega = omega)

#' @title Independent selection weights
#'
#' @description Draw each non-reference weight independently on its declared
#' scale. The most significant bin has weight one.
#'
#' @param prior A scalar [prior()] for each free weight.
#'
#' @param scale Use `"omega"` for weights with nonnegative support or
#' `"log_omega"` (also `"log"`) for log weights.
#'
#' @return A list specifying the weights for [prior_weightfunction()].
#'
#' @examples
#' prior_weightfunction("one-sided", steps = 0.025)
#' prior_weightfunction(
#'   side    = "one-sided",
#'   steps   = c(0.025, 0.5),
#'   weights = wf_fixed(c(1, 0.8, 0.6))
#' )
#' prior_weightfunction(weights = wf_independent(prior("normal", list(0, 1)), "log_omega"))
wf_independent <- function(prior, scale = "omega") {
  if (is.character(scale) && length(scale) == 1L && identical(scale, "log")) scale <- "log_omega"
  if (!inherits(prior,"bt_law") || !is.character(scale) || length(scale) != 1L ||
      !scale %in% c("omega","log_omega")) .invalid("Specify a scalar weight law on omega or log_omega.")
  if (scale == "omega" && prior$lower < 0) .invalid("Publication weights must have nonnegative support.")
  list(type = "independent", prior = prior, scale = scale)
}

prior_weightfunction <- function(side = "one-sided", steps = c(.025, .05),
                                 weights = wf_cumulative(), reference = "most_significant",
                                 prior_weights = 1, model = selection_model()) {
  if (!inherits(model, "bt_selection")) .invalid("Supply a selection_model declaration.")
  if (is.character(side) && length(side) == 1L) {
    if (identical(side, "one")) side <- "one-sided"
    if (identical(side, "two")) side <- "two-sided"
  }
  if (!side %in% c("one-sided","two-sided") || !identical(reference, "most_significant") ||
      !is.numeric(steps) || !length(steps) || any(!is.finite(steps)) ||
      any(diff(c(0, steps, 1)) <= 0)) .invalid("Supply increasing p-value cuts inside (0, 1).")
  size <- length(steps) + 1L
  if (identical(weights$type, "cumulative")) {
    if (is.null(weights$alpha)) weights$alpha <- rep(RoBMA.get_option("default_bias_weightfunction.alpha"), size)
    if (!is.numeric(weights$alpha) || length(weights$alpha) != size ||
        any(!is.finite(weights$alpha) | weights$alpha <= 0)) .invalid("Invalid Dirichlet concentrations.")
  } else if (identical(weights$type, "fixed")) {
    w <- weights$omega
    if (!is.numeric(w) || length(w) != size || any(!is.finite(w) | w < 0) || w[1L] != 1) {
      .invalid("Supply one nonnegative weight per bin with first weight one.")
    }
  } else if (identical(weights$type, "independent")) {
    weights <- wf_independent(weights$prior, weights$scale)
  } else .unsupported("This weight law")
  .mechanism("selection", prior_weights, side = side, steps = steps, weights = weights, model = model)
}

# A product rule ignores the publication column.
#' @name selection_model
#' @aliases NULL selection_model
#' @title Declare the publication event and its population
#'
#' @description Choose which random deviations to integrate when normalizing
#' selection probabilities and how to combine publication weights. Supply this
#' BayesTools declaration to [prior_weightfunction()] as `model`.
#'
#' @details Integrated sources contribute covariance to the selection normalizer.
#' Conditioned sources contribute their realized shifts. Selection cutoffs use
#' the original sampling standard errors. Conditioning on the full sampling error
#' includes both diagonal and shared variation. These choices are separate from
#' prediction conditioning.
#'
#' A one-to-one grouping defines the estimate-level role even if the estimates
#' are dependent. Selection branches must agree on the source choices. Product
#' weights retain the dependence in integrated sources. Best-rule branches must
#' use the same publication partition. With no group column the best rule uses
#' the supplied cluster, or one group per estimate for an unclustered univariate
#' model. Supply an explicit column for a multivariate random structure.
#'
#' The `selection` argument of a fitting function configures generated weight
#' functions. A non-default setting must agree with the selection models in
#' explicit priors. For different rules across branches, declare each rule in its
#' own weight function and leave `selection` at its default.
#'
#' In the best rule, the smallest eligible p-value determines the bin even for
#' nonmonotone weights. Integrated covariance cannot connect different
#' publication groups. Conditioning on sampling errors requires positive fixed
#' weights. Non-unit observation powers require the product rule, integrated
#' sampling errors and a separate normalization event for each estimate.
#' Independence here is conditional on retained sources. A shared conditioned
#' cluster effect can still induce dependence between rows. Each power applies
#' to the whole normalized likelihood contribution of its estimate, including
#' the selection adjustment.
#'
#' @param estimate_random_effects Either \code{"condition"} or \code{"integrate"}
#' (default), for the declared estimate-level true-effect source. One-to-one
#' grouping determines this role in multivariate models. It does not imply
#' independent covariance.
#'
#' @param other_random_effects Either \code{"condition"} (default) or
#' \code{"integrate"}, for all remaining declared random-effect terms.
#'
#' @param known_sampling_variance Either \code{"condition"} or \code{"integrate"}
#' (default), for the complete sampling-error vector \eqn{e \sim N(0,V)}.
#' Conditioning retains its realized value during selection normalization.
#' Integration uses the full sampling covariance. This choice also applies to
#' univariate and independent sampling errors supplied through \code{vi} or
#' \code{sei}. It does not change \code{V}.
#'
#' @param weight_rule Either \code{"product"} (default), which multiplies
#' estimate weights without publication grouping, or \code{"best"}, which uses
#' the weight at the smallest p-value within each publication group.
#'
#' @param group A bare column name or one string. The best rule resolves it in
#' the analysis data. The product rule ignores the column.
#'
#' @return A `bt_selection` declaration with the source choices, rule and
#' deferred column name.
#'
#' @seealso [BayesTools::selection_model()], [bselmodel.mv()]
#'

#' @examples
#' prior_weightfunction(
#'   steps = .05,
#'   model = selection_model(known_sampling_variance = "condition")
#' )
#' prior_weightfunction(
#'   steps = .05,
#'   model = selection_model(weight_rule = "best", group = paper_id)
#' )
#' selection_model(weight_rule = "best", group = publication)
#' @usage
#' selection_model(
#'   estimate_random_effects = "integrate",
#'   other_random_effects = "condition",
#'   known_sampling_variance = "integrate",
#'   weight_rule = "product",
#'   group = NULL
#' )
.same_selection <- function(x, y) {
  fields <- c("estimate_random_effects", "other_random_effects", "known_sampling_variance", "weight_rule",
              if (identical(x$weight_rule, "best")) "group")
  identical(unclass(x)[fields], unclass(y)[fields])
}

.check_bias_type <- function(type) {
  if (!is.character(type) || length(type) != 1L || !type %in% c("2w", "6w", "PSMA", "PP")) {
    .invalid("Choose 2w, 6w, PSMA or PP.")
  }
  invisible(type)
}

.psma <- function(unit, type, model = selection_model()) {
  .check_bias_type(type)
  selection <- list()
  if (type != "PP") {
    cuts <- list(.05, c(.05, .1), .05, c(.025, .05), c(.05, .5), c(.025, .05, .5))
    if (type == "2w") cuts <- cuts[1:2]
    mass <- if (type == "PSMA") .5 else 1
    selection <- lapply(seq_along(cuts), function(i) {
      side <- if (i <= 2L) "two-sided" else "one-sided"
      prior_weightfunction(side, cuts[[i]], prior_weights = mass / length(cuts), model = model)
    })
  }
  if (type %in% c("2w","6w")) return(selection)
  weight <- if (type == "PP") .5 else .25
  c(selection, list(prior_PET("cauchy", list(0, RoBMA.get_option("default_bias_PET.scale")), prior_weights = weight),
                    prior_PEESE("cauchy", list(0, RoBMA.get_option("default_bias_PEESE.scale") * sqrt(2) / unit), prior_weights = weight)))
}

.branches <- function(x) {
  if (is.null(x) || identical(x, FALSE)) return(list())
  if (inherits(x, "bias_mechanism")) x <- list(x)
  if (!is.list(x) || !all(vapply(x, inherits, logical(1), "bias_mechanism"))) {
    .invalid("Supply declared publication bias mechanisms.")
  }
  unname(x)
}

.bias_plan <- function(branches, y, se, direction, exempt, alternative) {
  if (!length(branches)) return(NULL)
  if (!direction %in% c("positive","negative","detect")) .invalid("Unknown effect direction.")
  sign <- if (direction == "negative" || (direction == "detect" && stats::median(y) < 0)) -1 else 1
  if (!is.logical(exempt) || length(exempt) != length(y) || anyNA(exempt)) {
    .invalid("bias_exempt must give one logical flag per observation.")
  }
  kind <- vapply(branches, function(x) x$kind, "")
  mass <- vapply(branches, function(x) x$weight, numeric(1))
  if (!is.finite(sum(mass))) .invalid("Prior model masses must have a finite sum.")
  cuts <- sort(unique(c(0, unlist(lapply(branches, function(x) {
    if (x$kind != "selection") return(NULL)
    if (x$side == "one-sided") x$steps else c(x$steps / 2, 1 - x$steps / 2)
  })), 1)))
  map <- lapply(branches, function(x) {
    if (x$kind != "selection") return(NULL)
    p <- (cuts[-1] + cuts[-length(cuts)]) / 2
    if (x$side == "two-sided") p <- 2 * pmin(p, 1 - p)
    findInterval(p, x$steps) + 1L
  })
  # Canonical boundaries depend only on the cut, never on which other
  # models share it. The reflected cut is exactly the negative threshold.
  z <- -stats::qnorm(cuts)
  low <- cuts < .5 & cuts >= sqrt(.Machine$double.eps)
  z[low] <- stats::qnorm(1 - cuts[low])
  # Assign observations on the original outcome scale, the same scale used
  # for truncation in the graph. Mirror both the threshold and its inclusive
  # side for a two-sided rule. No p-value round trip at an exact boundary.
  reflected <- numeric()
  direct <- numeric()
  for (branch in branches) {
    if (branch$kind != "selection") next
    if (branch$side == "two-sided") {
      half <- branch$steps / 2
      reflected <- c(reflected, 1 - half)
      direct <- c(direct, half)
    } else direct <- c(direct, branch$steps)
  }
  if (any(diff(z) >= 0) || (length(z) > 2L && any(!is.finite(z[-c(1L, length(z))])))) {
    .invalid("A selection cut is beyond the available probability range.")
  }
  interior_cuts <- cuts[-c(1L, length(cuts))]
  reflected_flags <- as.numeric(interior_cuts %in% reflected)
  reflected_by_branch <- matrix(0, length(branches), length(interior_cuts))
  for (bi in seq_along(branches)) {
    br <- branches[[bi]]
    if (br$kind == "selection" && br$side == "two-sided" && length(interior_cuts)) {
      reflected_by_branch[bi, ] <- as.numeric(interior_cuts %in% (1 - br$steps / 2))
    }
  }
  plan <- list(branches = branches, kind = kind, alternative = alternative,
       prior = mass / sum(mass), sign = sign,
       cuts = cuts, map = map, z = z, direct = direct, reflected = reflected,
       reflected_flags = reflected_flags, reflected_by_branch = reflected_by_branch,
       exempt = exempt)
  plan$region <- .selection_regions(plan,y,se)
  plan
}

.selection_regions <- function(plan,y,se) {
  z <- plan$z
  sign <- plan$sign
  cuts <- plan$cuts
  direct <- plan$direct
  reflected <- plan$reflected
  exempt <- plan$exempt
  region <- rep(1L, length(y))
  for (j in which(is.finite(z))) {
    value <- sign * y
    limit <- z[j] * se
    boundary <- value == limit
    if (cuts[j] %in% intersect(direct, reflected) && any(boundary & !exempt)) {
      .invalid("Conflicting endpoint conventions at an observed selection boundary.")
    }
    region <- region + (value < limit | (boundary & cuts[j] %in% reflected))
  }
  region
}

.bias_code <- function(plan, policy = NULL) {
  nested <- .nested_weights(plan, policy)
  code <- monitor <- character()
  data <- samplers <- list()
  n <- length(plan$kind)
  odds <- character()
  odds_by_branch <- vector("list", n)
  if (!n) return(list(code = code, monitor = monitor, data = data, samplers = samplers,
                      nested_weights = nested, odds = odds, odds_by_branch = odds_by_branch))
  register <- function(node, role, scale, distribution, branches = NULL, dimension = 1L, dependent = FALSE) {
    if (is.null(scale)) return(invisible(NULL))
    gated <- n > 1L && length(branches) > 0L
    samplers[[length(samplers) + 1L]] <<- list(
      node = unname(node), role = role, gate = if (gated) "branch",
      active = if (gated) as.numeric(branches), scale = unname(scale),
      dimension = as.integer(dimension), dependent = dependent, distribution = distribution)
  }
  if (n > 1L) {
    data$branchmass <- plan$prior
    code <- "branch ~ dcat(branchmass)"
    register("branch", "branch", 1, "categorical")
  } else code <- "branch <- 1"
  if (nested$realized) {
    layout <- .nested_graph(nested$branches)
    code <- c(code, layout$code)
    register("nestedA", "weight", .25, "beta", nested$branches, dependent = TRUE)
    register("nestedV", "weight", 1/sqrt(12), "beta", nested$branches)
    register("nestedU", "weight", 1/sqrt(12), "beta", nested$branches[["fine"]])
  }
  monitor <- c(bias_indicator = "branch")
  slopes <- list(PET = character(), PEESE = character())
  bins <- length(plan$cuts) - 1L
  for (j in seq_len(n)) {
    p <- plan$branches[[j]]
    if (p$kind %in% names(slopes)) {
      raw <- paste0("slope", j)
      code <- c(code, bt_law_jags(p$law, raw))
      register(raw, "bias_slope", BayesTools::bt_sampler_scale(p$law), p$law$distribution, j)
      slopes[[p$kind]] <- c(slopes[[p$kind]], sprintf("%s * equals(branch, %d)", raw, j))
    }
    if (bins == 1L) next
    weights <- rep("1", bins)
    if (p$kind == "selection") {
      k <- length(p$steps) + 1L
      if (j %in% nested$branches) {
        weights <- layout$weights[[match(j, nested$branches)]][plan$map[[j]]]
      } else if (p$weights$type == "fixed") {
        weights <- sprintf("%.17g", p$weights$omega[plan$map[[j]]])
      } else if (p$weights$type == "independent") {
        nodes <- paste0("weight", j, "bin", seq.int(2L,k))
        code <- c(code, vapply(nodes, function(name) bt_law_jags(p$weights$prior, name), ""))
        scale <- BayesTools::bt_sampler_scale(p$weights$prior)
        for (node in nodes) register(node, "weight", scale, p$weights$prior$distribution, j)
        if (p$weights$scale == "log_omega") nodes <- paste0("exp(", nodes, ")")
        weights <- c("1", nodes)[plan$map[[j]]]
      } else {
        alpha <- paste0("alpha", j)
        data[[alpha]] <- p$weights$alpha
        node <- sprintf("part%d[1:%d]", j, k)
        code <- c(code, sprintf("%s ~ ddirch(%s[])", node, alpha))
        if (min(p$weights$alpha) < .5) {
          # The simplex cells still contain both tails after a cumulative
          # weight has rounded to one. Preserve the log ratios directly.
          b_odds <- if (n == 1L) paste0("weightOdds", seq_len(k - 1L)) else {
            paste0("weightOddsB", j, "_", seq_len(k - 1L))
          }
          code <- c(code, sprintf("%s <- log(sum(part%d[%d:%d])) - log(part%d[%d])",
                                  b_odds, j, 2:k, k, j, seq_len(k - 1L)))
          odds <- c(odds, b_odds)
          odds_by_branch[[j]] <- b_odds
        }
        total <- sum(p$weights$alpha)
        fraction <- p$weights$alpha / total
        scale <- sqrt(max(fraction * (1-fraction)) / (1 + total))
        if (is.finite(scale) && scale > 0) register(node, "weight", scale, "dirichlet", j, dimension = k)
        weights <- vapply(plan$map[[j]], function(i) {
          if (i == 1L) "1" else sprintf("sum(part%d[%d:%d])", j, i, k)
        }, "")
      }
    }
    code <- c(code, sprintf("w[%d,%d] <- %s", j, seq_len(bins), weights))
  }
  for (term in names(slopes)) {
    rhs <- if (length(slopes[[term]])) paste(slopes[[term]], collapse = " + ") else "0"
    code <- c(code, paste(term, "<-", rhs))
    if (length(slopes[[term]])) monitor[term] <- term
  }
  if (bins > 1L) {
    for (j in seq_len(bins)) {
      id <- paste0("omega", j)
      code <- c(code, sprintf("%s <- w[branch,%d]", id, j))
      monitor[sprintf("omega[%d]", j)] <- id
    }
  }
  list(code = code, monitor = monitor, data = data, samplers = samplers,
       nested_weights = nested, odds = odds, odds_by_branch = odds_by_branch)
}

# Native univariate selected-normal observation block (single vector node for
# independent models, one vector node per cluster for clustered models to keep
# per-cluster DAG locality). Exact equivalence to truncated dnorm * dcat, plus
# direct likelihood-power support without a Poisson zeros trick.
.observation_code <- function(plan, y, se, power = NULL, cluster = NULL) {
  if (is.null(plan)) {
    return(list(code = "for(i in 1:N){ y[i] ~ dnorm(linear[i], prec[i]) }", data = list(y = y)))
  }
  bins <- length(plan$cuts) - 1L
  if (bins == 1L || all(plan$exempt)) {
    return(list(data = list(y = y, eligible = as.numeric(!plan$exempt)), code = c(
      sprintf("for(i in 1:N){ obsMean[i] <- linear[i] %s eligible[i] * (PET * se[i] + PEESE * pow(se[i], 2)) }",
              if (plan$sign == 1) "+" else "-"),
      "for(i in 1:N){ y[i] ~ dnorm(obsMean[i], prec[i]) }")))
  }
  data <- list(y = plan$sign * y, eligible = as.numeric(!plan$exempt))
  if (plan$sign == 1) {
    code <- "for(i in 1:N){ obsMean[i] <- linear[i] + eligible[i] * (PET * se[i] + PEESE * pow(se[i], 2)) }"
    loc_name <- "obsMean"
  } else {
    code <- c(
      "for(i in 1:N){ obsMean[i] <- linear[i] - eligible[i] * (PET * se[i] + PEESE * pow(se[i], 2)); loc[i] <- -obsMean[i] }"
    )
    loc_name <- "loc"
  }
  data$cutoff <- plan$z[2:bins]
  data$region <- ifelse(plan$exempt, 0, as.numeric(plan$region))
  data$selPower <- if (is.null(power)) rep(1, length(y)) else as.numeric(power)
  if (is.null(cluster)) {
    code <- c(code, sprintf("y[1:N] ~ drmunisel(%s[], prec[], se[], cutoff[], w[branch,], region[], eligible[], selPower[])", loc_name))
    return(list(code = code, data = data))
  }
  groups <- split(seq_along(y), cluster)
  all_contig <- all(vapply(groups, function(r) identical(r, seq.int(r[1L], r[length(r)])), logical(1)))
  if (all_contig) {
    for (r in groups) {
      rng <- sprintf("%d:%d", r[1L], r[length(r)])
      code <- c(code, sprintf(
        "y[%s] ~ drmunisel(%s[%s], prec[%s], se[%s], cutoff[], w[branch,], region[%s], eligible[%s], selPower[%s])",
        rng, loc_name, rng, rng, rng, rng, rng, rng))
    }
    return(list(code = code, data = data))
  }
  y_all <- data$y
  reg_all <- data$region
  elig_all <- data$eligible
  pow_all <- data$selPower
  data$y <- data$region <- data$selPower <- NULL
  for (g in seq_along(groups)) {
    r <- groups[[g]]
    m <- length(r)
    data[[sprintf("obsC%d", g)]] <- y_all[r]
    data[[sprintf("seC%d", g)]] <- se[r]
    data[[sprintf("regC%d", g)]] <- reg_all[r]
    data[[sprintf("eligC%d", g)]] <- elig_all[r]
    data[[sprintf("powC%d", g)]] <- pow_all[r]
    data[[sprintf("rowsC%d", g)]] <- as.integer(r)
    code <- c(code,
      sprintf("for(p in 1:%d){ locC%d[p] <- %s[rowsC%d[p]]; precC%d[p] <- prec[rowsC%d[p]] }", m, g, loc_name, g, g, g),
      sprintf("obsC%d[1:%d] ~ drmunisel(locC%d[], precC%d[], seC%d[], cutoff[], w[branch,], regC%d[], eligC%d[], powC%d[])",
              g, m, g, g, g, g, g, g))
  }
  list(code = code, data = data)
}
