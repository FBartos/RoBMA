# Bias mechanisms are mutually exclusive. Branch weights are prior model
# masses. Selection weights are conditional publication probabilities.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' No publication bias
#'
#' Declares a branch for `.bias_plan()`.
#'
#' @section Model and estimand of the no-bias branch:
#' For Gaussian observations with baseline means \eqn{\mu_i}, set both
#' bias slopes to zero and the publication weight to one. Thus
#' \eqn{m_i=\mu_i} and \eqn{H(y)/E[H(Y)]=1} for every outcome.
#' `.mechanism()` stores this choice as `none` with its relative mass.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-bias-model-jumps.R`
#'
#' @param prior_weights Relative prior model mass.
#' @return A no-bias mechanism.
#' @name prior_none
#' @noRd
NULL

prior_none <- function(prior_weights = 1) {
  .mechanism("none", prior_weights)
}

.mechanism <- function(kind, mass, ...) {
  if (!.positive(mass)) .invalid("Supply a finite positive prior model weight.")
  structure(list(kind = kind, weight = mass, ...), class = "bias_mechanism")
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' PET slope prior
#'
#' Declares the regression adjustment used by `.bias_code()` and `.observation_code()`.
#'
#' @section Model and estimand of the PET slope:
#' In the PET branch the Gaussian location for an eligible row with
#' sampling SE \eqn{s_i} and expected direction \eqn{d=\pm1} is
#' \deqn{m_i=\mu_i+d\,\beta_{\rm PET}s_i.}
#' Exempt rows keep \eqn{\mu_i}. The prior is the supplied scalar law
#' \eqn{P} restricted to `truncation` \eqn{A}, by default nonnegative.
#'
#' @section Derivation:
#' 1. Conditioning gives \eqn{P(\beta\in B)=P(B\cap A)/P(A)}.
#'    Pass `distribution`, `parameters` and `truncation` to BayesTools
#'    `prior()` and store the law separately from the branch mass.
#'
#' @section What must not change:
#' The sign applies to the shift only. The bias-adjusted mean excludes it.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-prior-display.R`
#' * `tests/testthat/test-maths-m2.R`
#'
#' @param distribution Scalar prior family.
#' @param parameters Family parameters.
#' @param truncation Support limits.
#' @param prior_weights Relative prior model mass.
#' @return A PET mechanism.
#' @name prior_PET
#' @noRd
NULL

prior_PET <- function(distribution, parameters, truncation = list(lower = 0, upper = Inf),
                      prior_weights = 1) {
  .mechanism("PET", prior_weights, law = prior(distribution, parameters, truncation))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' PEESE slope prior
#'
#' Declares the regression adjustment used by `.bias_code()` and `.observation_code()`.
#'
#' @section Model and estimand of the PEESE slope:
#' In the PEESE branch the Gaussian location for an eligible row with
#' sampling SE \eqn{s_i} and expected direction \eqn{d=\pm1} is
#' \deqn{m_i=\mu_i+d\,\beta_{\rm PEESE}s_i^2.}
#' Exempt rows keep \eqn{\mu_i}. The prior is the supplied scalar law
#' \eqn{P} restricted to `truncation` \eqn{A}, by default nonnegative.
#'
#' @section Derivation:
#' 1. Conditioning gives \eqn{P(\beta\in B)=P(B\cap A)/P(A)}.
#'    Pass `distribution`, `parameters` and `truncation` to BayesTools
#'    `prior()` and store the law separately from the branch mass.
#'
#' @section What must not change:
#' The sign applies to the shift only. The bias-adjusted mean excludes it.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-prior-display.R`
#' * `tests/testthat/test-maths-m2.R`
#'
#' @param distribution Scalar prior family.
#' @param parameters Family parameters.
#' @param truncation Support limits.
#' @param prior_weights Relative prior model mass.
#' @return A PEESE mechanism.
#' @name prior_PEESE
#' @noRd
NULL

prior_PEESE <- function(distribution, parameters, truncation = list(lower = 0, upper = Inf),
                        prior_weights = 1) {
  .mechanism("PEESE", prior_weights, law = prior(distribution, parameters, truncation))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Cumulative relative publication weights
#'
#' Declares the monotone prior for `prior_weightfunction()`.
#'
#' @section Model and estimand of cumulative weights:
#' In increasing p-value order let \eqn{D\sim\operatorname{Dirichlet}(\alpha)}
#' with one spacing per bin. Define
#' \deqn{\omega_j=\sum_{k=j}^K D_k,\qquad \omega_1=1.}
#'
#' @section Derivation:
#' 1. The spacings are \eqn{D_j=\omega_j-\omega_{j+1}} with
#'    \eqn{\omega_{K+1}=0}. Their nonnegativity orders the weights.
#'    Using free coordinates \eqn{D_{2:K}} gives triangular Jacobian one.
#'    Thus the density on the ordered region is
#'    \deqn{\frac{\Gamma(\sum_j\alpha_j)}{\prod_j\Gamma(\alpha_j)}\prod_j(\omega_j-\omega_{j+1})^{\alpha_j-1}.}
#' 2. Store `alpha`. `prior_weightfunction()` fills missing concentrations
#'    from the package option and `.bias_code()` sums the simplex cells.
#'
#' @section What must not change:
#' Use tail sums in local bin order. Reflected bins reuse the same draw.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-prior-display.R`
#' * `tests/testthat/test-nested-weights.R`
#'
#' @param alpha Positive concentrations or NULL for the default.
#' @return A cumulative weight declaration.
#' @name wf_cumulative
#' @noRd
NULL

wf_cumulative <- function(alpha = NULL) list(type = "cumulative", alpha = alpha)
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Fixed relative publication weights
#'
#' Declares constants for `prior_weightfunction()`.
#'
#' @section Model and estimand of fixed weights:
#' The prior on the local weight vector is the point mass
#' \eqn{\delta_{\omega}}, with \eqn{\omega_1=1} and \eqn{\omega_j\ge0}.
#' Store `omega` for direct lookup by `.bias_code()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-prior-display.R`
#' * `tests/testthat/test-maths-m2.R`
#'
#' @param omega Relative weights in increasing p-value order.
#' @return A fixed weight declaration.
#' @name wf_fixed
#' @noRd
NULL

wf_fixed <- function(omega) list(type = "fixed", omega = omega)
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Independent relative publication weights
#'
#' Declares a common scalar prior for `prior_weightfunction()`.
#'
#' @section Model and estimand of independent weights:
#' Keep \eqn{\omega_1=1}. Draw independent \eqn{X_j\sim P} for each
#' local bin \eqn{j>1}. Use \eqn{\omega_j=X_j} on the nonnegative weight
#' scale or \eqn{\omega_j=\exp X_j} on the log scale.
#'
#' @section Derivation:
#' 1. Store `prior` and `scale`. `.bias_code()` samples on the declared
#'    scale. For a continuous log law the inverse derivative gives
#'    \deqn{f_\omega(w)=f_X(\log w)/w,\qquad w>0.}
#'    A point mass moves to its exponential with its probability unchanged.
#'
#' @section What must not change:
#' Independence is between local bins. No ordering constraint is implied.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-maths-m2.R`
#' * `tests/testthat/test-evidence.R`
#'
#' @param prior Scalar BayesTools law.
#' @param scale Weight or log-weight scale.
#' @return An independent weight declaration.
#' @name wf_independent
#' @noRd
NULL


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

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Step selection by significance
#'
#' Binds a weight prior to the candidate law and publication rule in `.selection_plan()`.
#'
#' @section Model and estimand of the selection mechanism:
#' For a Gaussian candidate \eqn{Y} conditional on retained sources, let
#' \eqn{z_i=dY_i/s_i}, using direction \eqn{d} and sampling SE \eqn{s_i}.
#' Use \eqn{p_i=\Phi(-z_i)} or \eqn{2\Phi(-|z_i|)} for one or two sides.
#' `steps` divides these p-values into intervals in increasing order with
#' relative weights \eqn{\omega_j}. Publication reweights the candidate law
#' \deqn{dP_{\rm pub}(y)=H(y)\,dP(y)/E_P[H(Y)].}
#'
#' @section Derivation:
#' 1. With `size` equal to the number of cuts plus one, anchor the
#'    most significant interval at one. Use `wf_cumulative()`, `wf_fixed()`
#'    or `wf_independent()` for the other local weights.
#' 2. `model` specifies the retained sources. `Event::observed()` multiplies
#'    eligible weights or takes one weight per publication at its smallest
#'    eligible p-value. Integrating the numerator gives the denominator.
#'
#' @section What must not change:
#' Weights are relative. They need not be probabilities. Keep the prior mass of the mechanism separate.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-selection-grouped.R`
#' * `tests/testthat/test-selection-target.R`
#'
#' @param side One or two sides.
#' @param steps Increasing p-value thresholds.
#' @param weights Local weight declaration.
#' @param reference Most significant bin.
#' @param prior_weights Relative prior model mass.
#' @param model Selection source roles and publication rule.
#' @return A step selection mechanism.
#' @name prior_weightfunction
#' @noRd
NULL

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

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Default alternative publication-bias mixture
#'
#' Supplies the alternative mechanisms for model averaging.
#'
#' @section Model and estimand of default bias branch probabilities:
#' Conditional on the alternative, `2w` and `6w` are uniform over two
#' or six selection models. `PP` is uniform over PET and PEESE. `PSMA`
#' assigns half to the six selection models together and one quarter to
#' each regression. All selection branches use `wf_cumulative()`.
#'
#' @section Derivation:
#' 1. The first two `cuts` are two-sided \eqn{(.05),(.05,.10)}.
#'    The other four are one-sided \eqn{(.05),(.025,.05),(.05,.5),(.025,.05,.5)}.
#'    Divide `mass` by the number included. `PP` omits these models.
#' 2. For each regression use a half-Cauchy with density
#'    \eqn{2/[\pi a(1+(\beta/a)^2)]} on \eqn{\beta\ge0}.
#'    PET uses its configured scale. PEESE multiplies its configured scale
#'    by \eqn{\sqrt2/\mathrm{unit}}. Scaling an outcome and its SE by
#'    \eqn{c>0} preserves the PET slope and divides the PEESE slope by
#'    \eqn{c}, since its predictor scales by \eqn{c^2}.
#'
#' @section What must not change:
#' The null mechanism is added separately. Pass the same selection declaration to all generated weight functions.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-model-resolution.R`
#' * `tests/testthat/test-restored-behaviour.R`
#'
#' @param unit Unit-information SD on the analysis scale.
#' @param type Ensemble preset.
#' @param model Selection declaration.
#' @return List of alternative mechanisms with relative masses.
#' @noRd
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

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Common significance partition and prior branch probabilities
#'
#' Prepares the shared grid used by `.bias_code()` and `.selection_plan()`.
#'
#' @section Model and estimand of the bias mixture:
#' Select branch \eqn{B} with \eqn{P(B=j)=a_j/\sum_k a_k} for relative
#' prior masses \eqn{a_j}. All branches share direction \eqn{d}, specified
#' or detected from the median retained outcome. For Gaussian estimates
#' use the signed upper-tail probability \eqn{p=\Phi(-d y/s)} with sampling
#' SE \eqn{s}. The common partition must reproduce every branch's local weight.
#'
#' @section Derivation:
#' 1. Normalize `mass` to `prior`. Use negative `sign` for negative
#'    direction or a negative median under detection, positive otherwise.
#' 2. A two-sided threshold \eqn{t} satisfies
#'    \deqn{2\min(p,1-p)\le t\iff p\le t/2\ \text{or}\ p\ge1-t/2.}
#'    Pool both cuts with the one-sided cuts and endpoints. Each open
#'    interval has constant local rank. Evaluate at its midpoint for `map`.
#' 3. For each interior cut \eqn{c} use `z` \eqn{=\Phi^{-1}(1-c)=-\Phi^{-1}(c)}.
#'    `.selection_regions()` starts in bin one and increments for
#'    \eqn{d y<s z}, also for equality at a reflected cut. Conflicting
#'    inclusions at an observed eligible tie are refused. Keep both union
#'    and branch-specific reflection flags.
#'
#' @section What must not change:
#' Keep the fitted outcome scale. Assign ties directly without recomputing p-values. Preserve physical bins for exempt rows.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-maths-m2.R`
#' * `tests/testthat/test-selection-target.R`
#'
#' @param branches Bias mechanisms.
#' @param y Retained outcomes.
#' @param se Sampling SEs.
#' @param direction Positive, negative or detected.
#' @param exempt Row exemption flags.
#' @param alternative Alternative branch indicators.
#' @return Branch probabilities, sign, cuts, local maps and observed regions, or NULL.
#' @noRd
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

# See `.bias_plan()` for the model and derivation.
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

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Gated slopes and publication weights
#'
#' Writes the bias part of the JAGS graph for `.observation_code()` and `.selection_graph()`.
#'
#' @section Model and estimand of the active bias parameters:
#' For categorical branch \eqn{B} with probabilities `plan$prior` and
#' branch-specific slope and weight laws, the active slope of type \eqn{t}
#' and common-bin weight at \eqn{k} are
#' \deqn{\beta_t=\sum_{j:\mathrm{kind}_j=t}\mathbf1_{B=j}\beta_j,\qquad w_k=\omega_{B,\mathrm{map}_B(k)}.}
#' Non-selection branches supply unit weights.
#'
#' @section Derivation:
#' 1. Use `dcat` or fix `branch` for a singleton. BayesTools
#'    `bt_law_jags()` receives each slope law and node. Multiply the
#'    resulting node by the branch indicator and sum within type.
#' 2. For selection, index fixed values or independent draws from
#'    `bt_law_jags()` by `plan$map`, exponentiating log weights.
#'    For `wf_cumulative()` take tail sums of `part` from `ddirch`
#'    or the equivalent pair from `.nested_graph()`.
#' 3. For small concentrations monitor the log odds of each remaining
#'    fraction from the cells themselves
#'    \deqn{\log\frac{\omega_{i+1}/\omega_i}{1-\omega_{i+1}/\omega_i}=\log\sum_{k>i}D_k-\log D_i.}
#' 4. `bt_sampler_scale()` receives the scalar law for proposal scales.
#'    For Dirichlet cells use the largest marginal SD, since with
#'    \eqn{A=\sum_i\alpha_i} and `fraction` \eqn{f_i=\alpha_i/A},
#'    \eqn{D_i\sim\operatorname{Beta}(\alpha_i,A-\alpha_i)} has variance
#'    \eqn{f_i(1-f_i)/(A+1)}.
#'
#' @section What must not change:
#' Use the branch indicator even when all weights equal one. Inactive regression slopes contribute zero.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-nested-weights.R`
#' * `tests/testthat/test-sparse-selection.R`
#' * `tests/testthat/test-bias-model-jumps.R`
#'
#' @param plan Bias plan.
#' @param policy Sampler options.
#' @return Graph code, data, monitors, sampler metadata and weight coordinates.
#' @noRd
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
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Independent and conditionally independent selected normals
#'
#' Writes Gaussian observations for independent estimates or retained cluster intercepts.
#'
#' @section Model and estimand of the scalar observation likelihood:
#' For row \eqn{i} let \eqn{s_i} be its sampling SE and \eqn{\tau_i} its
#' heterogeneity SD. In a cluster let \eqn{\gamma_g\sim N(0,1)} independently
#' and let \eqn{\rho} be the between-cluster variance share. Set \eqn{\rho=0}
#' for independent estimates. With direction \eqn{d} and eligibility \eqn{e_i},
#' \deqn{m_i=\eta_i+\tau_i\sqrt{\rho}\gamma_{g(i)}+d e_i(\beta_{\rm PET}s_i+\beta_{\rm PEESE}s_i^2),\qquad v_i=s_i^2+(1-\rho)\tau_i^2.}
#' Given retained effects, candidates are independent \eqn{N(m_i,v_i)}.
#' Let \eqn{h_i(y)} be the active relative weight of the signed outcome
#' or one for exempt rows. The likelihood with case powers \eqn{a_i} is
#' \deqn{\prod_i\left[\frac{\varphi((y_i-m_i)/\sqrt{v_i})\,h_i(y_i)}{\sqrt{v_i}\,E[h_i(Y_i)]}\right]^{a_i}.}
#'
#' @section Derivation:
#' 1. Add the gated slope terms to `linear` to form `obsMean`.
#'    `prec` is \eqn{1/v_i}. With no active partition the unpowered
#'    density uses `dnorm`.
#' 2. Orient both data and mean by \eqn{d} (absolute Jacobian one).
#'    For descending `cutoff` values with infinite endpoints, `drmunisel`
#'    uses `region` for the numerator and normal interval masses for
#'    \deqn{E[h_i(Y_i)]=\sum_j w_j\left[\Phi((s_i c_{j-1}-d m_i)/\sqrt{v_i})-\Phi((s_i c_j-d m_i)/\sqrt{v_i})\right].}
#' 3. `selPower` multiplies the entire normalized log density.
#'    Grouping nodes by cluster changes only indexing. For scattered
#'    rows use `rowsC` indices for both means and precisions.
#'
#' @section What must not change:
#' The shared cluster effect stays outside each row normalizer. Use the sampling SE for selection. Ordinary powered Gaussian rows have a separate graph in the caller.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-selection-target.R`
#' * `tests/testthat/test-maths-m2.R`
#'
#' @param plan Bias plan or NULL.
#' @param y Outcomes.
#' @param se Sampling SEs.
#' @param power Case powers for selected nodes.
#' @param cluster Retained cluster labels.
#' @return Observation code and aligned data.
#' @noRd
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
