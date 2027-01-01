# Normalize each observation family exactly once before compiling predictors.

.numeric_rows <- function(x, n, name, positive = FALSE, counts = FALSE) {
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) != n || any(!is.finite(x)) ||
      (positive && any(x <= 0)) || (counts && any(x < 0 | x != floor(x)))) {
    .invalid(paste("Invalid", name, "values. Supply one valid value per row."))
  }
  as.numeric(x)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Raw arm data and descriptive effect sizes
#'
#' Prepare both the likelihood data and a normal approximation for displays.
#'
#' @section Model and estimand of the descriptive count contrast:
#' For independent binomial arms the target is the difference of log odds.
#' For independent Poisson arms it is the difference of log rates. Return
#' a continuity-corrected plug-in estimate `y` and approximate standard error `se`.
#'
#' @section Derivation:
#' 1. For OR, recover the event and nonevent counts \eqn{a,b,c,d} from
#'    cells or arm totals. If any cell vanishes add one half to all four.
#'    With these `cells` the estimate is \eqn{\log(ad/bc)}.
#'    The logit derivative \eqn{1/[p(1-p)]} and binomial proportion
#'    variance \eqn{p(1-p)/n} give \eqn{1/a+1/b} for arm one.
#'    Add independent arm variances to get \eqn{\mathrm{se}^2=1/a+1/b+1/c+1/d}.
#' 2. For IRR add one half to both event counts if either vanishes.
#'    At fixed exposures \eqn{t_j} use \eqn{\log(x_1/t_1)-\log(x_2/t_2)}.
#'    The log derivative and Poisson variance give \eqn{x_j/x_j^2} per arm,
#'    hence \eqn{\mathrm{se}^2=1/x_1+1/x_2}.
#'
#' @section What must not change:
#' `counts` retains the original events and totals or exposures for `.count_graph()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-sampling-graph.R`
#' @noRd
.count_data <- function(column, measure) {
  bin <- identical(measure, "OR")
  if (!bin && measure != "IRR") .invalid("GLMMs require OR or IRR.")
  one <- column(if (bin) "ai" else "x1i")
  n <- length(one)
  if (!n) .invalid("Missing paired count data.")
  arm <- function(key, denom, other) {
    y <- .numeric_rows(column(key), n, key, counts = TRUE)
    size <- column(denom)
    if (bin) {
      complement <- column(other)
      if (!is.null(complement)) {
        total <- y + .numeric_rows(complement, n, other, counts = TRUE)
        if (!is.null(size) && !identical(as.numeric(size), total)) .invalid("Counts disagree with arm totals.")
        size <- total
      }
    }
    size <- .numeric_rows(size, n, denom, positive = TRUE, counts = bin)
    if (bin && any(y > size)) .invalid("More events than trials.")
    list(x = y, n = size)
  }
  a <- if (bin) arm("ai", "n1i", "bi") else arm("x1i", "t1i", NULL)
  b <- if (bin) arm("ci", "n2i", "di") else arm("x2i", "t2i", NULL)
  # A continuity correction is confined to the descriptive effect sizes.
  if (bin) {
    cells <- cbind(a$x, a$n - a$x, b$x, b$n - b$x)
    cells <- cells + .5 * (rowSums(cells == 0) > 0)
    y <- drop(log(cells) %*% c(1,-1,-1,1))
    se <- sqrt(rowSums(1 / cells))
  } else {
    x <- cbind(a$x,b$x) + .5 * (a$x == 0 | b$x == 0)
    y <- log(x[,1] / a$n) - log(x[,2] / b$n)
    se <- sqrt(rowSums(1 / x))
  }
  list(y = y, se = se, counts = data.frame(x1 = a$x, x2 = b$x, n1 = a$n, n2 = b$n),
       family = if (bin) "binomial" else "poisson")
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Priors for arm midpoints
#'
#' Resolve the common prior law used independently for each pair.
#'
#' @section Model and estimand of the midpoint prior:
#' For OR, the midpoint on the link scale is \eqn{\mathrm{logit}(\pi_i)}
#' with a proper probability prior. For IRR the midpoint is a log rate
#' \eqn{\phi_i}. The two predictors in `.pair_log_rows()` average to this
#' midpoint for every value of the contrast.
#'
#' @section Derivation:
#' 1. Use `prior_baserate` or \eqn{\pi_i\sim\mathrm{Beta}(1,1)}.
#'    Restrict an admissible unbounded continuous law to the probability
#'    interval, normalizing by its retained mass. Fixed probabilities are interior.
#' 2. Use `prior_lograte` or \eqn{\phi_i\sim N(c,s^2)} with `default_lograte.sd`
#'    as \eqn{s}. For pooled events `total` \eqn{X} and exposure \eqn{T},
#'    the common-rate score \eqn{X-T e^c=0} gives `center` \eqn{=\log X-\log T}.
#'    Zero events require an explicit prior.
#' 3. Pass `law` and the midpoint name to `BayesTools::bt_law_jags()` for validation.
#'
#' @section What must not change:
#' The default Poisson center uses all retained counts. Deletion calculations
#' integrate against that fitted law, without re-estimating the center.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-midpoint-grid.R`
#' @noRd
.midpoint <- function(counts, family, get_arg) {
  if (family == "normal") return(NULL)
  if (family == "binomial") {
    law <- get_arg("prior_baserate")
    if (.improper_law(law)) .improper_prior("The baseline rates need a proper prior.")
    if (is.null(law) || (inherits(law, "bt_law") && law$distribution == "uniform" &&
                         identical(c(law$lower, law$upper), c(0,1)))) law <- prior("beta", list(1,1))
    if (!inherits(law, "bt_law") || inherits(law, c("structured_law", "bt_mixture")) ||
        (law$distribution == "point" && !.positive(law$lower * (1-law$lower)))) {
      .invalid("Supply a scalar baseline probability prior with any fixed value strictly inside (0,1).")
    }
    if (law$lower < 0 || law$upper > 1) {
      if ((law$lower < 0 && is.finite(law$lower)) || (law$upper > 1 && is.finite(law$upper))) {
        .invalid("Finite baseline probability bounds must be inside [0,1].")
      }
      warning("The baseline probability prior was restricted to [0,1].", call. = FALSE)
      law$lower <- max(0, law$lower)
      law$upper <- min(1, law$upper)
    }
  } else {
    law <- get_arg("prior_lograte")
    if (.improper_law(law)) .improper_prior("The baseline rates need a proper prior.")
    if (is.null(law)) {
      total <- sum(counts$x1 + counts$x2)
      if (!total) .invalid("No events. Specify prior_lograte explicitly.")
      center <- log(total) - log(sum(counts$n1 + counts$n2))
      law <- prior("normal", list(center, RoBMA.get_option("default_lograte.sd")))
    }
    if (!inherits(law, "bt_law") || inherits(law, c("structured_law", "bt_mixture"))) .invalid("Supply a scalar log-rate prior.")
  }
  bt_law_jags(law, "midpoint")
  law
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Sampling error from independent and shared sources
#'
#' Declare the sampling covariance before row selection.
#'
#' @section Model and estimand of the sampling factor representation:
#' For independent standard normal vectors \eqn{e,z}, sampling error is
#' \eqn{\epsilon=D^{1/2}e+Lz}, with \eqn{D=\mathrm{diag}(\text{diagonal})}
#' and \eqn{L} the `loading` matrix. The target is its covariance.
#'
#' @section Derivation:
#' The cross terms have mean zero. Store the two parts of \eqn{V=D+LL^\top}
#' so that row selection can act on both covariance axes.
#'
#' @section What must not change:
#' The selection rule applies to the whole sampling error.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-model-resolution.R`
#' @name known_v_factor
#' @noRd
NULL

#' @title Declare a diagonal-plus-factor sampling covariance
#'
#' @description Construct the known sampling covariance
#' `diag(diagonal, nrow = length(diagonal)) +
#' tcrossprod(loading)`. Each loading column represents a shared source of
#' sampling variation.
#'
#' @details The loading matrix and diagonal define one sampling covariance. The
#' `known_sampling_variance` choice in [selection_model()] applies to the whole
#' sampling error, including both parts. Specify publication groups separately.
#' The resulting covariance must satisfy the requirements of [brma.mv()].
#'
#' Supply one loading row per original estimate before subsetting. The analysis
#' constructs the covariance matrix and selects the retained rows on both axes.
#' The resulting sampling variances must be positive for fitting. Overlap
#' between samples or a shared control arm can induce nonzero loadings on the
#' same column. The covariance of two different rows is the inner product of
#' their loading vectors. A list of square matrices supplied directly as `V`
#' instead places them in order along the diagonal, with zero covariance
#' between blocks. For new sampling-dependent predictions, align `V_new` with
#' the rows of `newdata`.
#'
#' @param diagonal Nonempty numeric vector of finite, nonnegative residual
#' sampling variances.
#'
#' @param loading Finite numeric matrix with one row per estimate. Zero columns
#' give a diagonal covariance.
#'
#' @return A `known_v_factor` list with `diagonal` and `loading` for `V` in a
#' multivariate analysis or `V_new` in prediction.
#'
#' @examples
#' known_v_factor(c(0.01, 0.02), matrix(c(0.1, 0.1), ncol = 1))
known_v_factor <- function(diagonal, loading) {
  if (!is.numeric(diagonal) || !is.null(dim(diagonal)) || !length(diagonal) ||
      any(!is.finite(diagonal) | diagonal < 0) || !is.matrix(loading) ||
      !is.numeric(loading) || nrow(loading) != length(diagonal) || any(!is.finite(loading))) {
    .invalid("Supply nonnegative sampling variances and an aligned finite loading matrix.")
  }
  structure(list(diagonal = diagonal, loading = loading), class = "known_v_factor")
}

# A prior of one term or of a scale regression cannot divide the heterogeneity.
.refuse_r2 <- function(input) {
  if (inherits(input, "bt_r2") || is.list(input) && any(vapply(input, inherits, NA, "bt_r2"))) {
    .invalid("prior_R2() is the prior of all moderators together, supplied as 'prior_mods = prior_R2()'.")
  }
}

#' @name prior_informed
#' @aliases NULL prior_informed
#' @title Informed Prior
#'
#' @description Create an empirical prior for an effect or heterogeneity.
#'
#' @details The van Erp prior on the heterogeneity SD is inverse gamma with
#' shape 1 and scale 0.15. The Oosterwijk prior is a Student t with location
#' 0.35, scale 0.102 and three degrees of freedom, truncated below at zero. For
#' medicine, choose `"Cochrane"` or a subfield. Effect priors are centered
#' Student t laws. Heterogeneity priors are inverse gamma except for risk
#' differences, which use a normal law truncated below at zero. Missing
#' calibrations raise `BayesTools_informed_unavailable`.
#'
#' Further details can be found in
#' \insertCite{erp2017estimates;textual}{RoBMA},
#' \insertCite{gronau2017bayesian;textual}{RoBMA},
#' \insertCite{bartos2021bayesian;textual}{RoBMA}, and
#' \insertCite{bartos2023empirical;textual}{RoBMA}.
#'
#' @param name Use `"van Erp"` for heterogeneity, `"Oosterwijk"` for a positive
#' effect, or a name in `BayesTools::prior_informed_medicine_names` for medicine.
#'
#' @param parameter For medicine supply `"effect"` or `"heterogeneity"`. The two
#' psychology priors set this automatically.
#'
#' @param type Effect measure for medicine, one of `"smd"`, `"logOR"`, `"logRR"`,
#' `"RD"` and `"logHR"`. An unavailable calibration raises an error. Psychology
#' priors use `"smd"`.
#'
#' @return A BayesTools prior with a `provenance` attribute recording the
#' calibration.
#'
#' @seealso \code{\link[BayesTools:prior_informed]{BayesTools::prior_informed()}}
#'
#' @references
#' \insertAllCited{}
#' @usage
#' prior_informed(name, parameter = NULL, type = "smd")
NULL

# Freeze a declaration once per term. A named pool takes all unassigned
# slopes or its declared set. Explicit omissions still own the named term.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' One prior declaration per formula term
#'
#' Use the fitted basis of `.fixed_design()`, whose contrasts come from
#' `.assign_contrasts()`.
#'
#' @section Model and estimand of the grouped slope prior:
#' For design columns \eqn{X_t} of term \eqn{t}, the fitted contribution
#' is \eqn{X_t\beta_t}. Resolve a law for the full vector \eqn{\beta_t}
#' in this basis. A shared shrinkage group can span several such terms.
#'
#' @section Derivation:
#' 1. Exclude the intercept. Reserve explicit omissions with zero points
#'    before passing `design` and `declared` to `BayesTools::bt_expand_priors()`.
#'    Expansion refuses a prior that does not fit the contrasts of its term,
#'    such as a scalar normal law for a mean-difference factor. Collect the
#'    accepted laws by term, unchanged, and restore the omissions. Only the
#'    contrast of a group of the remaining terms is dropped, because its
#'    interactions can have those of other main effects.
#' 2. On centered factor axes a joint spherical Student law has density
#'    proportional to \eqn{(1+\|\beta_t\|^2/(\nu s^2))^{-(\nu+k)/2}}
#'    for zero center, dimension \eqn{k}, scale \eqn{s} and degrees of freedom
#'    \eqn{\nu}. `BayesTools::prior_factor()` with `"mt"` or `"mcauchy"`
#'    (\eqn{\nu=1}) uses one shared inverse-chi scale and requires zero
#'    location and no truncation. Preserve multipliers and inclusion weights.
#' 3. One prior for all terms can be a factor prior. The coefficient of a numeric
#'    term then has its one-dimensional law, which is the same normal, Student
#'    or Cauchy law. Refuse a joint Student law for several numeric columns.
#'
#' @section What must not change:
#' A joint Student law generally differs from a product of scalar Student laws.
#' Never convert a stated prior into another one.
#'
#' @section Decisions:
#' `2027-01-01-contrasts-decide-the-prior-family`
#'
#' @section Checks:
#' `tests/testthat/test-joint-priors.R` and `tests/testthat/test-restored-behaviour.R`
#' @noRd
.group_priors <- function(design, input) {
  if (is.null(input)) return(NULL)
  .refuse_r2(input)
  terms <- setdiff(unique(design$terms), "intercept")
  scalar <- inherits(input, "bt_law")
  if (scalar) {
    if (!length(terms)) .invalid("A slope prior needs at least one fitted slope.")
    if (identical(input$distribution, "regularized") && is.null(input$factor_law)) {
      if (is.null(input$terms)) input$terms <- terms
      if (!all(input$terms %in% terms)) .invalid("Unknown member of a shrinkage group.")
      input <- setNames(rep(list(input), length(input$terms)), input$terms)
    } else {
      input <- setNames(rep(list(input), length(terms)), terms)
    }
  }
  if (!is.list(input) || (length(input) && (is.null(names(input)) || anyNA(names(input)) ||
      any(!nzchar(names(input))) || anyDuplicated(names(input))))) {
    .invalid("Supply a scalar law or distinct named term and pool declarations.")
  }
  if (!length(input)) return(NULL)
  omitted <- vapply(input, function(x) is.null(x) || identical(x, FALSE), logical(1))
  if (!all(names(input)[omitted] %in% terms)) .invalid("Unknown omitted formula term.")
  declared <- input
  declared[omitted] <- list(prior("point", list(0)))
  # The design has the contrasts of a group of the remaining terms, whose
  # interactions can have those of other main effects.
  rest <- vapply(declared, function(law) .shrinkage_group(law) && is.null(law$terms), logical(1)) & !names(declared) %in% terms
  declared[rest] <- lapply(declared[rest], function(law) {
    law["contrast"] <- list(NULL)
    law
  })
  expanded <- BayesTools::bt_expand_priors(design, declared)
  if (!all(names(expanded) %in% design$ids)) .invalid("Unknown formula prior or shrinkage group.")
  assigned <- unique(design$terms[design$ids %in% names(expanded)])
  setNames(lapply(assigned, function(term) {
    if (term %in% names(input)[omitted]) return(NULL)
    coordinates <- design$ids[design$terms == term]
    law <- expanded[[coordinates[1L]]]
    if (is.null(law) || !all(vapply(expanded[coordinates], identical, logical(1), law))) {
      .invalid("Declare one prior for the whole formula term.")
    }
    axes <- strsplit(term, ":", fixed = TRUE)[[1L]]
    if (!is.null(law$contrast) && !any(axes %in% names(design$levels))) {
      if (!scalar && (!identical(law$distribution, "regularized") || !is.null(law$factor_law))) .invalid("A factor prior needs a categorical axis.")
      if (identical(law$distribution, "ordered")) .invalid("Use a named ordered term and separate numeric priors.")
      if (!is.null(law$factor_law) && length(coordinates) > 1L) {
        .invalid(paste0("A multivariate factor prior is not defined for the columns of ", term, ". State a prior of this term by its name."))
      }
      if (!is.null(law$factor_law)) return(structure(law$factor_law, inclusion = attr(law, "inclusion", exact = TRUE),
                                                          multiply_by = attr(law, "multiply_by", exact = TRUE)))
      if (!identical(law$distribution, "regularized")) law["contrast"] <- list(NULL)
    }
    law
  }), assigned)
}

.scale_intercept <- function(law, multiplier) {
  if (!inherits(law, "bt_law") || inherits(law, "structured_law") ||
      inherits(law, "bt_dirichlet") || !is.null(law$contrast) || law$upper <= 0 ||
      (is.finite(law$lower) && law$lower < 0)) {
    stop(errorCondition("A prior_scale intercept must be a strictly positive SD prior.",
                        class = c("RoBMA_prior_error", "RoBMA_input_error", "RoBMA_error"), call = NULL))
  }
  law <- .nonnegative_law(law, "The prior_scale intercept was truncated to positive standard deviations.")
  .rescale_law(law, multiplier)
}

#' @name prior_regularized
#' @aliases NULL prior_regularized
#' @title Regularized Regression Priors
#'
#' @description Set ridge, lasso, or horseshoe priors for moderator or scale
#' regression coefficients. A named group in \code{prior_mods} or
#' \code{prior_scale} can share one shrinkage scale across its terms. The
#' intercept retains its own prior. For a centered factor, lasso shrinks the
#' length of the fitted contrast vector and horseshoe assigns one local scale to
#' that vector. Treatment and independent contrasts have coordinate-wise
#' shrinkage. The scale is in fitted coefficient units, so the same scale can
#' give different prior spreads for factor-level effects under different
#' contrasts. An interaction inherits its factors' fitted codings. To change the
#' coding of a factor in the interaction, specify it on that factor's main
#' effect.
#'
#' @param family One of \code{"ridge"}, \code{"lasso"}, and \code{"horseshoe"}.
#'
#' @param scale A positive number fixing the global scale, or a proper scalar
#' continuous prior with positive support from which to learn it. The scale is in
#' fitted coefficient units. For a single lasso coefficient it is the Laplace
#' scale. For a centered factor it scales the Euclidean norm in the group-lasso
#' density.
#'
#' @param terms Optional character vector of fixed-effect term labels. Place a
#' group under its own name in the formula prior list. Omitting \code{terms}
#' selects the non-intercept terms without a prior of their own. A name can have
#' letters, digits, spaces, dots, dashes and underscores. It must not be a variable
#' of the formula or start with \code{mu_} or \code{log_tau_}. Separate named
#' groups have independent scales, even if they use the same scale prior. A
#' multi-column term uses its fitted coefficient basis.
#'
#' @param slab_scale Positive scale of the Student-t slab for the regularized
#' horseshoe. The default \code{NULL} selects the classical horseshoe.
#'
#' @param slab_df Positive degrees of freedom of the Student-t slab.
#'
#' @param contrast Optional factor coding, for example `"treatment"`,
#' `"independent"`, `"meandif"` or `"orthonormal"`. It applies to
#' the main effects in the group and to factors without a main effect.
#'
#' @return A structured BayesTools prior of class `bt_law`.
#'
#' @seealso \code{\link[BayesTools]{prior_regularized}}
#'
#' @examples
#' global <- prior("cauchy", list(0, 0.2), list(0, Inf))
#' moderator_priors <- list(
#'   shrinkage = prior_regularized("horseshoe", terms = c("age", "dose"),
#'                                scale = global, slab_scale = 2, slab_df = 4)
#' )
#' # Jointly shrink the contrasts of a design factor in a meta-regression.
#' design_priors <- list(
#'   design_group = prior_regularized("lasso", terms = "design", scale = 0.3,
#'                                    contrast = "meandif")
#' )
#' @usage
#' prior_regularized(
#'   family,
#'   scale,
#'   terms = NULL,
#'   slab_scale = NULL,
#'   slab_df = 4,
#'   contrast = NULL
#' )
NULL

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Heterogeneity regression and prior groups
#'
#' Resolve the priors that determine `.study_scales()`.
#'
#' @section Model and estimand of the row SD regression:
#' For standardized or original design row \eqn{z_i} excluding the intercept,
#' the heterogeneity SD is \eqn{\tau_i=\tau_0\exp(z_i^\top\alpha)}.
#' For a component this gives its root SD. `.component_scales()` multiplies
#' it by the square root of the block's variance share.
#'
#' @section Derivation:
#' 1. The log-SD intercept corresponds to a baseline SD \eqn{\tau_0}.
#'    A named alternative intercept passes through `.scale_intercept()`
#'    as a positive SD law. Otherwise the heterogeneity declaration supplies it.
#'    No log-density Jacobian is needed because the prior is on the SD itself.
#' 2. `.group_priors()` supplies slope declarations. A missing default
#'    alternative is \eqn{N(0,s^2)} with the configured informed or unit
#'    information slope SD. `.rescale_law()` passes each law and `multiplier`
#'    to `BayesTools::bt_rescale()`.
#' 3. Align priors and nulls by design ID and group columns by `scale:` term.
#'    A default averaging null fixes the slope at zero. Explicit omission
#'    can leave one law alone. A single-model spike supplies its own null.
#'
#' @section What must not change:
#' A common scale needs an alternative with positive SD support. Outside
#' multivariate models a point-zero SD null is rejected for a single model
#' and removed with a warning under averaging. Where admitted, a zero
#' baseline gives zero row SDs. A zero slope gives a multiplier of one.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-component-scale.R` and `tests/testthat/test-restored-behaviour.R`
#' @noRd
.scale_plan <- function(formula, data, multiplier, get_arg, scale, coding, multiple, prefix = "log_tau") {
  if (is.null(formula)) return(NULL)
  if (!inherits(formula, "formula")) .invalid("Supply scale as a one-sided formula.")
  if (attr(stats::terms(formula), "intercept") == 0L) {
    warning("Intercept cannot be omitted from the scale regression. Adding the scale intercept.", call. = FALSE)
    formula <- stats::update.formula(formula, ~ . + 1)
  }
  .refuse_r2(get_arg("prior_scale"))
  supplied <- .mark_spikes(get_arg("prior_scale"))
  excluded <- get_arg("prior_scale_null")
  conflict <- function(key) {
    stop(errorCondition(paste("The scale intercept conflicts with", key),
                        class = c("RoBMA_prior_intercept_conflict", "RoBMA_input_error"), call = NULL))
  }
  intercept <- intercept_null <- NULL
  if ("intercept" %in% names(excluded)) conflict("prior_scale_null")
  if ("intercept" %in% names(supplied)) {
    sentinel <- new.env(parent = emptyenv())
    for (key in c("prior_heterogeneity", "prior_heterogeneity_null")) {
      if (!identical(get_arg(key, sentinel), sentinel)) conflict(key)
    }
    split <- .take_spikes(supplied["intercept"])
    intercept_null <- split$nulls$intercept
    intercept <- .scale_intercept(split$laws$intercept, multiplier)
    supplied$intercept <- NULL
  }
  design <- .fixed_design(formula, data, prefix, scale, coding, supplied, excluded,
                          get_arg("formula_parsing", "declared"), "'scale'")
  if (!"intercept" %in% design$terms) .invalid("Scale regression needs a positive scale intercept.")
  slopes <- which(design$terms != "intercept")
  active <- .take_spikes(.group_priors(design, supplied))
  laws <- function(null) {
    input <- if (!null) active$laws else if (multiple) .group_priors(design, excluded) else active$nulls
    result <- setNames(lapply(slopes, function(i) {
      key <- design$terms[i]
      law <- if (inherits(input, "bt_law")) input else input[[key]]
      if (!null && key %in% names(input) && (is.null(law) || identical(law, FALSE))) return(NULL)
      if (null && (identical(law, FALSE) || (is.null(law) && key %in% names(input)))) return(NULL)
      if (null && !multiple && is.null(law)) return(NULL)
      if (is.null(law)) {
        setting <- if (is.null(get_arg("prior_informed_field"))) "default_UISD.scale" else "default_informed_priors.scale"
        law <- if (null) prior("point", list(0)) else prior("normal", list(0, RoBMA.get_option(setting)))
      }
      if (!inherits(law, "bt_law")) .invalid("Expected a prior for each scale term.")
      .rescale_law(law, multiplier)
    }), design$ids[slopes])
    Filter(Negate(is.null), result)
  }
  priors <- laws(FALSE)
  nulls <- if (multiple || length(active$nulls)) laws(TRUE) else list()
  for (id in setdiff(design$ids[slopes], names(priors))) {
    if (multiple && is.null(nulls[[id]])) .invalid("A scale term needs an alternative or null prior.")
    priors[[id]] <- if (multiple) nulls[[id]] else prior("point", list(0))
    nulls[[id]] <- NULL
  }
  list(design = design, intercept = intercept, intercept_null = intercept_null, priors = priors[design$ids[slopes]], nulls = nulls,
       group = if (length(slopes)) paste0("scale:",design$terms[slopes]) else character())
}

.categorical <- function(x) is.factor(x) || is.character(x) || is.logical(x)

#' @name prior_R2
#' @aliases NULL prior_R2
#' @title Moderators That Divide the Total Heterogeneity
#'
#' @description With `prior_mods = prior_R2()` the moderators and the random effects
#' divide the total heterogeneity, whose prior is `prior_heterogeneity`. The first prior of
#' `prior_R2()` is that of the share of the moderators. See the details of [brma()].
#' A factor with `"meandif"` or `"orthonormal"` contrasts has one share, and all its levels have the same prior,
#' whatever their numbers of estimates. The variance of its effects counts every level equally.
#'
#' @param total Prior of the share of the moderators.
#' @param concentration Dirichlet concentration of the division between the moderators, one
#' number or one for each moderator by name.
#' @param inclusion Inclusion probabilities of the moderators in the model-averaged functions,
#' one half by default: a named list, or a prior of their common inclusion rate.
#' @param gate_action With `"absorb"`, the default, the random effects take the share of an
#' excluded moderator. With `"redistribute"` the other moderators divide it, or the random effects
#' take it if there are none. The total keeps its prior under both. With `"remove"` the share leaves the model, so that the
#' random effects and the included moderators keep their priors. `prior_heterogeneity` is then the prior of the
#' total of the model with all moderators, and the total is smaller without some of them.
#' @param dilution Exponent of the penalty for overlapping moderators in the prior of the
#' models. Zero applies none.
#' @param share,total_inclusion,kernel,weights Settings of other models in
#' [BayesTools::prior_R2()]. Leave them at their defaults.
#'
#' @return A declaration for `prior_mods`.
#'
#' @seealso [BayesTools::prior_R2()], [summary_R2()]
#' @usage
#' prior_R2(
#'   total = prior("beta", list(1, 1)),
#'   concentration = 1,
#'   share = prior("beta", list(1, 1)),
#'   inclusion = NULL,
#'   gate_action = NULL,
#'   total_inclusion = NULL,
#'   kernel = "exact",
#'   dilution = 0,
#'   weights = NULL
#' )
NULL

#' @name prior_ordered
#' @aliases NULL prior_ordered
#' @title Ordered Factor Prior
#'
#' @description Create priors on ordered factor effects by separating a scalar
#' total effect from its allocation across ordered-level increments.
#'
#' @details In a fitted model, the total sets the direction and size of the
#' change. The nonnegative shares divide that change among successive
#' increments. With K levels, cumulative coding has K - 1 increments.
#' Cumulative level coding has K increments and the total is the last level's
#' effect relative to the baseline preceding the first level.
#'
#' In an interaction of ordered factors, each slice has one total and a
#' separate allocation per ordered factor. Multiply the total by the product of
#' the corresponding shares to obtain an increment coefficient. Other factors
#' in a mixed interaction keep their own coding. A contrast needing partial
#' allocations from several ordered factors can be unavailable for prior
#' projection even when the term can be fitted.
#'
#' @param total Proper scalar prior for the total change.
#'
#' @param allocation Fixed nonnegative shares summing to one, a Dirichlet prior
#' or `list(alpha = ...)` with positive concentrations. The default uses a flat
#' Dirichlet allocation with dimension determined by the term. For multiple
#' ordered factors use a list named by factor, for example `list(a = c(.4, .6),
#' b = list(alpha = c(2, 1)))` for two three-level factors with cumulative
#' coding.
#'
#' @param contrast With `"cumulative"` the first level is zero and the total is
#' the first-to-last difference. With `"cumulative_levels"` the first level also
#' receives an increment from a zero baseline.
#'
#' @param id Optional identifier for sharing compatible allocations across
#' terms. For several ordered factors supply a named character vector, such as
#' `c(a = "first", b = "second")`. Each total keeps its own prior.
#'
#' @param prior_weights Positive prior model weight.
#'
#' @return A structured BayesTools prior of class `bt_law`.
#'
#' @seealso [BayesTools::prior_ordered()]
#' @usage
#' prior_ordered(
#'   total,
#'   allocation = NULL,
#'   contrast = "cumulative",
#'   id = NULL,
#'   prior_weights = 1
#' )
NULL

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Factor contrasts under declared formula parsing
#'
#' @section Model and estimand of the declared factor basis:
#' The contrast matrix fixes the design columns \eqn{X_t} for term \eqn{t}.
#' Its coefficient prior induces a law on the contribution \eqn{X_t\beta_t}.
#' Alternative and null priors must use the same basis.
#'
#' @section Derivation:
#' 1. Start with a common coding or one per factor. A prior on a term with
#'    one factor sets that axis. Check both prior lists for conflicts.
#'    A shrinkage group sets the axes of its main effects, and those that
#'    have no main effect (`.group_members()`). If a group that names its
#'    terms or has no such axis states a contrast, its terms must have it. Names
#'    that are neither terms nor plain names of a group are refused
#'    (`.check_prior_names()`).
#' 2. Interactions with several factors inherit their axes. A declared
#'    contrast must match at least one axis, and all axes for a regularized
#'    pool without a factor law.
#' 3. `.assign_contrasts()` does this for both parsers. With R parsing an
#'    interaction sets no axis. `.fixed_design()` gives one outside of shrinkage
#'    groups the contrast of its own prior.
#' 4. `.check_interactions()` compares the contrasts stated for the other
#'    interactions with the fitted ones. With R parsing these are the ones of the
#'    final design, where level indicators fit a treatment and an independent
#'    prior.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-joint-priors.R` and `tests/testthat/test-model-resolution.R`
#' @noRd
.resolve_contrasts <- function(formula, data, coding, alternative, null) {
  factors <- c(intersect(all.vars(formula), names(data)[vapply(data, .categorical, logical(1))]), .derived_factors(formula, data))
  # A column that is only read by a function, such as f in factor(f), has no coding.
  factors <- intersect(factors, names(BayesTools::bt_formula_axes(formula, data)))
  if (!length(factors)) return("treatment")
  if (is.null(names(coding))) {
    if (length(coding) != 1L) .invalid("Use a single coding or name each categorical predictor.")
    coding <- setNames(rep(coding, length(factors)), factors)
  }
  assigned <- .assign_contrasts(attr(stats::terms(formula), "term.labels"), factors, coding, alternative, null)
  .check_interactions(assigned$interactions, function(entry) assigned$coding[entry$axes])
  assigned$coding
}

.contrast_conflict <- function(name) {
  stop(errorCondition(paste("Conflicting prior contrasts for", name),
                      class = c("RoBMA_prior_contrast_conflict", "RoBMA_prior_error", "RoBMA_input_error"), call = NULL))
}

# Derivation in .resolve_contrasts(). Returns the contrasts of the factors, and
# the stated contrasts of interactions, which .check_interactions() compares with
# the fitted ones. With 'by_term' (R parsing) an interaction never sets those of a
# factor, and one outside of shrinkage groups has its own.
.assign_contrasts <- function(labels, factors, coding, alternative, null, by_term = FALSE) {
  # A main effect owns its own axis. A mixed interaction may carry
  # either factor's scalar law without recoding the other factor.
  declared <- list()
  interactions <- list()
  grouped <- c(.grouped_terms(alternative, labels), .grouped_terms(null, labels))
  for (input in list(alternative, null)) {
    if (is.null(input)) next
    # One prior of all terms states the coding of every factor.
    scalar <- inherits(input, "bt_law")
    if (scalar) input <- setNames(rep(list(input), length(factors)), factors)
    for (term in names(input)) {
      law <- input[[term]]
      if (!inherits(law, "bt_law") || is.null(law$contrast)) next
      keys <- if (!is.null(law$terms)) law$terms else term
      if (.shrinkage_group(law) && (!is.null(law$terms) || !scalar && (by_term || !term %in% labels))) {
        members <- .group_members(input, term, labels)
        axes <- lapply(strsplit(members, ":", fixed = TRUE), intersect, x = factors)
        own <- vapply(factors, function(axis) if (axis %in% labels) axis %in% members else axis %in% unlist(axes), NA)
        keys <- factors[own]
        # A contrast that the members do not have is refused if the group names
        # them or has no factor that it could be for.
        if (!is.null(law$terms) || term %in% labels || !any(own)) {
          entries <- Map(function(member, x) list(term = member, axes = x, law = law), members, axes)
          interactions <- c(interactions, Filter(function(entry) length(entry$axes), entries))
        }
      } else if (by_term) {
        keys <- intersect(keys, c(factors, grouped))
      }
      for (key in keys) {
        axes <- intersect(factors, strsplit(key, ":", fixed = TRUE)[[1L]])
        if (!length(axes)) next
        if (length(axes) > 1L || by_term && key != axes) {
          interactions[[length(interactions) + 1L]] <- list(term = key, axes = axes, law = law)
          next
        }
        if (!is.null(declared[[axes]]) && !identical(declared[[axes]], law$contrast)) .contrast_conflict(axes)
        declared[[axes]] <- law$contrast
        coding[axes] <- law$contrast
      }
    }
  }
  if (!all(factors %in% names(coding)) || anyNA(coding[factors])) .invalid("Name each categorical predictor's coding.")
  list(coding = coding[factors], interactions = interactions)
}

.check_interactions <- function(interactions, fitted) {
  for (entry in interactions) {
    law <- entry$law
    coded <- fitted(entry)
    if (.shrinkage_group(law)) .check_pooled_contrast(law$contrast, coded)
    if (!law$contrast %in% coded) .invalid("The interaction prior conflicts with the fitted contrasts of its factors.")
  }
  invisible(NULL)
}

# Categorical predictors made by a function, such as factor(x) and cut(x, breaks)
# Model and estimand in .resolve_contrasts().
.derived_factors <- function(formula, data) {
  axes <- BayesTools::bt_formula_axes(formula, data)
  names(Filter(function(axis) isTRUE(axis$categorical), axes[setdiff(names(axes), names(data))]))
}
