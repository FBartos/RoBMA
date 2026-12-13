#' @title Predict From brma Object
#'
#' @description \code{predict.brma} predicts values
#'
#' @inheritParams summary.brma
#' @param probs quantiles of the posterior samples to be displayed when the
#' returned `brma_samples` object is printed. Defaults to `c(.025, .975)`.
#' @param newdata prediction data. Defaults to \code{NULL}, which predicts the
#'   observed design rows. \code{TRUE} returns a single aggregated prediction at
#'   the average fitted design (the scalar parameter for models without
#'   moderators or scale predictors, otherwise the arithmetic mean across the
#'   fitted rows of the location and of the observation-specific
#'   heterogeneity): the pooled location (\code{type = "terms"}), the pooled
#'   heterogeneity (\code{"terms.scale"}), a new true effect (\code{"estimate"}),
#'   or a new cluster effect added to the pooled location (\code{"cluster"},
#'   multilevel models only). It is the quantity reported by
#'   \code{\link{pooled_effect}} and \code{\link{pooled_heterogeneity}} without
#'   the prediction interval columns, requires marginal depth, and is not
#'   available for \code{type = "response"}, which needs observation-level
#'   sampling variance. Marginal new-effect predictions may use an explicit data frame or
#'   named list with one row per target effect and every variable used by the
#'   requested fixed, scale, and random-effect designs. Missing ordinary
#'   grouping-only identifiers are synthesized as row-specific new levels;
#'   known-\code{R} grouping identifiers must be supplied. Outcome columns are
#'   optional for \code{type = "terms"} unless PET/PEESE bias terms are included
#'   via \code{bias_adjusted = FALSE}. Missing values are rejected; prediction
#'   never drops rows silently. Binomial GLMM response predictions require arm
#'   totals \code{n1i} and \code{n2i}; supply the totals alone, optionally with
#'   event counts \code{ai} and \code{ci}, or supply the four cell counts
#'   \code{ai}, \code{bi}, \code{ci}, and \code{di}. Supplied cells and totals
#'   must agree. Poisson GLMM response predictions require exposures \code{t1i}
#'   and \code{t2i}; event counts \code{x1i} and \code{x2i} are optional. For
#'   known-\code{V} \code{brma.mv()} response prediction, explicit
#'   \code{newdata} also requires sampling covariance through \code{V_new}. Product-only
#'   selection models require no publication-group column. Normal-outcome
#'   response predictions require \code{sei} or \code{vi} in explicit
#'   \code{newdata} (supplied through \code{V_new} for known-\code{V} models).
#'   With \code{bias_adjusted = FALSE}, PET/PEESE location and latent
#'   predictions (\code{type = "terms"} or \code{"estimate"}) and normal
#'   selected latent predictions
#'   (\code{type = "estimate"}) require them as well. Gaussian sampling SEs used in
#'   prediction follow the ranges in \code{\link{data_input}}. Exactly zero
#'   sampling SE is allowed where the prediction admits it. If an active
#'   selection branch uses \code{weight_rule = "best"}, unadjusted selection
#'   predictions also need its publication groups to be resolvable in the
#'   prediction data, unless every predicted row is exempt from publication
#'   bias.
#'   Fitted-row predictions reuse their publication-bias exemptions. For
#'   explicit new rows, supply a logical \code{bias_exempt} column when the
#'   fit contains exempt rows and the requested prediction uses publication
#'   bias (\code{bias_adjusted = FALSE}). For fits without exempt rows,
#'   omission treats all new rows as susceptible to the fitted
#'   publication-bias component.
#' @param type type of prediction to be performed. Options are:
#' \itemize{
#'   \item \code{"terms"} (alias: \code{"marginal"}): fixed location
#'   parameters only, \eqn{X\beta}.
#'   \item \code{"estimate"} (alias: \code{"effect"}): latent true effects.
#'   The random-effect distribution is selected by \code{conditioning_depth}.
#'   \item \code{"response"} (alias: \code{"outcome"}): Predicted observed values (yi).
#'   Adds the outcome sampling distribution to the corresponding latent-effect
#'   target.
#'   \item \code{"terms.scale"}: Scale parameter (tau), incorporating scale
#'   regression if present. For \code{brma.mv()} random-formula models,
#'   returns a named list of component-specific \code{brma_samples} matrices,
#'   whether or not scale formulas are present.
#' }
#' The released \code{"cluster"} and \code{"blup"} spellings are retained as
#' compatibility shortcuts for conditional location samples: they fix
#' \code{conditioning_depth = "cluster"} and \code{"estimate"}, respectively.
#' Use \code{fitted()} or \code{blup()} when conditional means are the intended
#' quantity.
#' @param conditioning_depth random-effect conditioning depth for
#'   \code{type = "estimate"} and \code{"response"}. \code{"marginal"}
#'   (default) predicts new latent effects, \code{"cluster"} conditions on the
#'   fitted cluster effect and predicts a new estimate within that cluster, and
#'   \code{"estimate"} predicts the fitted latent effect. Cluster depth is
#'   available only for specialized multilevel models fitted with
#'   \code{cluster}. Non-marginal prediction is
#'   currently restricted to \code{newdata = NULL}, where fitted identities are
#'   unambiguous.
#' @param as_measure logical; whether to convert GLMM response predictions from
#' simulated counts to continuity-corrected effect-size estimators (logOR for
#' binomial, logIRR for Poisson). Defaults to \code{TRUE}. Only relevant for
#' GLMM models with \code{type = "response"}. When \code{FALSE}, returns raw
#' frequency data (counts). Use \code{type = "estimate"} for latent logOR/logIRR
#' predictions.
#' @param output_measure effect-size measure for location/effect predictions.
#' Defaults to the fitted measure. Supported conversions are among \code{"SMD"},
#' \code{"COR"}, \code{"ZCOR"}, and \code{"OR"}; \code{"RR"}, \code{"HR"},
#' \code{"IRR"}, \code{"RD"}, and \code{"GEN"} can only be returned on their
#' fitted measure. Use \code{transform = "EXP"} for ratio-scale output from
#' log-scale measures.
#' @param transform optional display transformation. Currently \code{"EXP"}
#' exponentiates log-scale measures \code{"OR"}, \code{"RR"}, \code{"HR"},
#' and \code{"IRR"}.
#' @param bias_adjusted whether predictions should adjust for publication bias.
#' Defaults to \code{TRUE}. When \code{TRUE}:
#' \itemize{
#'   \item PET/PEESE terms are NOT added to the mean parameter (mu), returning
#'   the bias-corrected effect estimate.
#'   \item For \code{type = "response"} with selection models, samples from
#'   the ordinary normal predictive distribution instead of the selected-normal
#'   distribution, simulating what would be observed without publication bias.
#' }
#' When \code{FALSE}:
#' \itemize{
#'   \item PET/PEESE terms ARE added to mu, returning predictions that include
#'   the expected bias (i.e., what we expect to observe given publication bias).
#'   \item For \code{type = "response"} with selection models, samples from
#'   the selected-normal distribution reflecting the selective publishing
#'   process.
#' }
#' For new outcomes, unadjusted selection predictions draw retained contexts
#' from their original Gaussian law, then sample each full publication event
#' conditional on that context. Selected latent predictions additionally
#' reconstruct the integrated true effects conditional on the selected
#' response. At estimate depth, response prediction is a new replication event
#' conditional on the fitted latent true effects;
#' LOO-PIT instead uses deletion within the original publication event.
#' Retained estimate-level effects use their fitted posterior values at estimate
#' depth and fresh Gaussian draws for a new estimate within a fitted cluster.
#' The fitted selection specification and prediction conditioning depth are
#' separate choices.
#' @param conditional whether to return conditional posterior predictions for
#' RoBMA product-space objects. For location predictions, samples are conditioned
#' on the effect component; for \code{type = "terms.scale"}, samples are
#' conditioned on the heterogeneity component. Conditional samples are flattened
#' to one chain after subsetting posterior rows.
#' @param quiet logical; whether to suppress the informational messages when
#' conditional posterior samples are flattened to one chain and when an
#' aggregated prediction (\code{newdata = TRUE}) averages over the moderator
#' or scale model matrix.
#' @param V_new optional sampling covariance for explicit
#' \code{newdata} response or selected latent predictions from known-\code{V} \code{brma.mv()}
#' models. Accepts a vector of diagonal variances, a square covariance matrix,
#' a list of block covariance matrices, or a \code{\link{known_v_factor}}
#' declaration. Its total dimension must match \code{nrow(newdata)}.
#' It is required for explicit-newdata response predictions and unadjusted
#' selected latent predictions. Cross-covariance with observed rows is not supported.
#' Numerical symmetry is handled as for \code{V}: accepted off-diagonal pairs
#' are averaged internally; the supplied object and diagonal are unchanged.
#'
#' @details
#' Prediction has two independent axes. \code{type} selects the quantity:
#' fixed location (\code{"terms"}), latent true effect (\code{"estimate"}), or
#' observed outcome (\code{"response"}). \code{conditioning_depth} selects how
#' much of the fitted random-effect hierarchy is retained. In the specialized
#' multilevel model fitted with \code{cluster},
#' \eqn{y_{ij} = X_{ij}\beta + u_j + v_{ij} + \epsilon_{ij}}, the targets are:
#' \itemize{
#'   \item \code{"marginal"}: condition on neither \eqn{u_j} nor \eqn{v_{ij}};
#'   \item \code{"cluster"}: condition on fitted \eqn{u_j}, but draw a new
#'   \eqn{v_{ij}};
#'   \item \code{"estimate"}: draw the fitted latent effect from its posterior.
#' }
#' \code{type = "response"} adds \eqn{\epsilon} to the selected latent-effect
#' target. For normal fitted effects this includes the conditional latent
#' uncertainty, not only the BLUP mean. \code{blup()} and \code{fitted(...,
#' conditioning_depth = "estimate")} remain the conditional-mean interfaces.
#'
#' For admitted weighted Gaussian selection models, reconstruction of fitted
#' integrated true effects uses the normalized conditional kernel
#' \eqn{N(u;0,\tau^2)N(y;c+u,s^2)^w}. Its conditioning variance is
#' \eqn{s^2/w}; the fitted global posterior and retained latent contributions
#' remain the supplied posterior. This post-fit augmentation does not assert
#' that likelihood powering commutes with integrating a latent effect.
#' Estimate-depth estimate and response targets record this policy and the
#' row-aligned likelihood weights in \code{RoBMA_target$latent_augmentation}.
#' Response replication adds the original sampling variance \eqn{s^2}.
#'
#' Ordinary independent Gaussian selection predictions use exact diagonal-cell
#' chunk pricing after conservative fixed-geometry and output reserves. Other
#' model structures retain the dense covariance charge under the same budget.
#' The \code{RoBMA.known_v_covariance_max_bytes} option controls covariance
#' chunk memory. Selected predictions are reproducible for a fixed seed and
#' chunk budget, but changing this option can change the returned seeded draw
#' sequence because chunking changes the order of random-number consumption.
#'
#' \code{newdata} supplies design values and grouping identities; it does not
#' select an estimand. Consequently, marginal prediction has the same law for
#' \code{newdata = NULL} and an equivalent explicit design. Matching fitted
#' grouping labels retains the requested dependence among new marginal draws
#' but does not reuse fitted random effects. Cluster- and estimate-depth
#' predictions require fitted identities and therefore currently reject
#' explicit \code{newdata}.
#'
#' For binomial and Poisson GLMM response predictions, estimate depth uses the
#' fitted posterior nuisance base rate \eqn{\pi_i} or rate \eqn{\phi_i}.
#' Marginal and cluster depths describe a new estimate and therefore draw a new
#' nuisance rate independently from its model prior. Those predictions contain
#' a prior-predictive nuisance-rate component, which can dominate their width
#' when the nuisance prior is diffuse; fitted \eqn{\pi_i}/\eqn{\phi_i} values are
#' never silently reused for a marginal or cluster target.
#'
#' For RoBMA product-space objects, conditional posterior predictions subset
#' posterior rows according to model indicators. This removes the original
#' chain structure, so returned \code{brma_samples} objects are intentionally
#' stored as one flattened chain.
#'
#' Note that in contrast to \link[metafor]{predict}, the \code{type = "response"} produces
#' predictions for the new effect size estimates. To obtain results corresponding to
#' metafor's predict function, use \code{type = "terms"} for the mean effect size
#' and \code{type = "estimate"} for true effects (prediction interval), with
#' \code{bias_adjusted = FALSE} for PET/PEESE models.
#'
#' \strong{Likelihood weights:} If the model was fitted with \code{weights},
#' the weights affect the posterior fit, log-likelihood, LOO/WAIC, and
#' existing-data conditional diagnostics such as BLUP shrinkage and leverage.
#' They do not change the observation-level sampling error used by
#' \code{type = "response"} for normal models: response predictions simulate
#' raw future effect-size estimates with the supplied \code{sei}, not
#' \code{sei / sqrt(weight)}.
#'
#' For known-\code{V} \code{brma.mv()} models, explicit \code{newdata}
#' response and unadjusted selected latent prediction require \code{V_new}.
#' Random-formula models preserve
#' the joint random-effect structure selected by \code{conditioning_depth} and
#' then add \code{V} or \code{V_new} sampling noise. Cross-covariance with
#' observed rows is not supported. Explicit
#' \code{newdata} estimate/response predictions are not
#' available for \code{brma.mv()} objects with marginalized known-\code{R}
#' blocks, because their row multipliers are fitted-row metadata.
#' \code{brma.mv()} prediction results carry a
#' \code{brma_mv_prediction_target} attribute recording the formula,
#' random-effect, and response-generation target used.
#'
#' For known-\code{V} models, the conditional random-effect predictions require
#' applying the inverse of the marginal covariance. A covariance that is too
#' ill-conditioned for that (a reciprocal condition number of about \code{2e-10}
#' or less in any posterior draw used) is unavailable: the call stops with an
#' error of class \code{RoBMA_known_v_precision_unavailable}, whose parent class
#' is \code{RoBMA_numerical_unavailable}, instead of returning a rounded number.
#' The condition carries the draw positions (\code{rows}) and their
#' \code{reciprocal_condition}.
#'
#' @examples \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE) &&
#'     requireNamespace("metafor", quietly = TRUE)) {
#'   data(dat.bcg, package = "metadat")
#'   dat <- metafor::escalc(
#'     measure = "RR",
#'     ai      = tpos,
#'     bi      = tneg,
#'     ci      = cpos,
#'     di      = cneg,
#'     data    = dat.bcg
#'   )
#'
#'   fit <- brma(
#'     yi      = yi,
#'     vi      = vi,
#'     mods    = ~ ablat + year,
#'     data    = dat,
#'     measure = "RR",
#'     seed    = 1,
#'     silent  = TRUE
#'   )
#'
#'   predict(fit, type = "terms")
#'   predict(fit, newdata = TRUE, type = "terms")
#'   predict(fit, newdata = data.frame(ablat = 50, year = 1970),
#'           type = "estimate")
#'   predict(fit, type = "estimate")
#' }
#' }
#'
#' @return A \code{brma_samples} object containing posterior samples. For
#' \code{brma.mv()} random-formula \code{type = "terms.scale"} predictions,
#' returns a named list of component-specific \code{brma_samples} objects; with
#' \code{newdata = TRUE} this component result is the \code{component = "all"}
#' result of \code{\link{pooled_heterogeneity}} (a named list for several
#' components, one \code{brma_samples} object for a single component), computed
#' with the arithmetic mean of the observation-specific tau of a scale formula;
#' its components are titled \dQuote{Pooled Heterogeneity (\verb{<block>})} and
#' \dQuote{Total Pooled Heterogeneity}.
#' When printed, each \code{brma_samples} object displays a summary table via
#' \code{BayesTools::ensemble_estimates_table}. The underlying samples matrix
#' can be accessed directly because the object inherits from matrix. For a
#' single \code{brma_samples} object, use \code{summary()}, or
#' \code{as.data.frame(summary(x))}, to obtain the summary table with component
#' and parameter identifiers; \code{as.data.frame(x)} returns the posterior
#' draws. A list of results (a \code{brma_samples_list}) coerces directly:
#' \code{as.data.frame()} of the list gives the summary table, and
#' \code{as.data.frame(format = "list")} retains separate tables. The samples
#' can also be converted to \pkg{posterior} draws formats
#' using \code{as_draws()} and related functions.
#' @seealso [pooled_effect()], [pooled_heterogeneity()], [blup()]
#' @export
predict.brma <- function(object, newdata = NULL, type = "terms",
                         as_measure = TRUE,
                         output_measure = NULL,
                         transform = NULL,
                         probs = c(.025, .975),
                         bias_adjusted = TRUE,
                         quiet = FALSE,
                         conditional = FALSE,
                         V_new = NULL,
                         conditioning_depth = "marginal",
                         ...){
  .require_analysis(object)

  if (isTRUE(newdata)) {
    return(.predict_brma_aggregate(
      object             = object,
      type               = type,
      probs              = probs,
      bias_adjusted      = bias_adjusted,
      output_measure     = output_measure,
      transform          = transform,
      conditional        = conditional,
      quiet              = quiet,
      caller             = "predict.brma()",
      dots               = list(...),
      as_measure         = as_measure,
      V_new              = V_new,
      conditioning_depth = conditioning_depth
    ))
  }

  conditioning_depth_specified <- !missing(conditioning_depth)

  context <- .predict_brma_context(
    object                       = object,
    newdata                      = newdata,
    V_new                        = V_new,
    type                         = type,
    conditioning_depth           = conditioning_depth,
    conditioning_depth_specified = conditioning_depth_specified,
    as_measure                   = as_measure,
    output_measure               = output_measure,
    transform                    = transform,
    probs                        = probs,
    bias_adjusted                = bias_adjusted,
    quiet                        = quiet,
    conditional                  = conditional,
    dots                         = list(...)
  )

  .with_native_threads(object, .predict_brma_from_context(context))
}


.predict_brma_from_context <- function(context) {

  type <- context[["type"]]
  if (isTRUE(context[["is_joint_selection"]]) &&
      !type %in% c("terms", "terms.scale")) {
    chunks <- .predict_brma_covariance_chunks(context)
    if (length(chunks) > 1L) {
      samples <- matrix(NA_real_, nrow(context[["posterior_samples"]]), context[["K"]])
      row_names <- NULL
      for (rows in chunks) {
        chunk <- context
        chunk[["posterior_samples"]] <- context[["posterior_samples"]][rows, , drop = FALSE]
        chunk[["return_raw_samples"]] <- TRUE
        result <- .predict_brma_from_context(chunk)
        samples[rows, ] <- result[["samples"]]
        if (!is.null(rownames(result[["samples"]]))) {
          if (is.null(row_names)) row_names <- character(nrow(samples))
          row_names[rows] <- rownames(result[["samples"]])
        }
      }
      dimnames(samples) <- list(row_names, colnames(result[["samples"]]))
      return(.predict_brma_finalize(
        context, samples, result[["title"]], result[["parameters"]], result[["effect"]]
      ))
    }
  }

  if (type == "terms") {
    return(.predict_brma_terms(context))
  }

  scale_state <- .predict_brma_scale_state(context)
  if (type == "terms.scale") {
    return(.predict_brma_scale(context, scale_state))
  }
  location_state <- .predict_brma_location_state(context, scale_state)

  if (type == "location") {
    mu_samples <- location_state[["mu"]]
    prefix <- if (context[["conditioning_depth"]] == "cluster") {
      "mu_cluster"
    } else {
      "theta"
    }
    colnames(mu_samples) <- paste0(prefix, "[", seq_len(context[["K"]]), "]")

    return(.predict_brma_finalize(
      context    = context,
      samples    = mu_samples,
      title      = if (context[["conditioning_depth"]] == "cluster") {
        "Cluster-Level Fitted Location:"
      } else if (context[["outcome_type"]] == "norm") {
        "True Effects (BLUP Means):"
      } else {
        "True Effect Posterior Draws:"
      },
      parameters = .conditional_effect_parameters(context[["object"]])
    ))
  }

  if (type == "estimate") {
    return(.predict_brma_estimate(context, location_state, scale_state))
  }

  ### create observed effects prediction
  if (type == "response") {
    return(.predict_brma_response(
      context        = context,
      location_state = location_state,
      scale_state    = scale_state
    ))
  }
}


.predict_brma_context <- function(
    object, newdata, V_new, type, conditioning_depth,
    conditioning_depth_specified, as_measure, output_measure, transform,
    probs, bias_adjusted, quiet, conditional, dots) {

  .warn_unused_dots(
    dots    = dots,
    allowed = c(".posterior_samples", ".bias_exempt"),
    caller  = "predict.brma()"
  )

  type <- match.arg(type, c("terms", "marginal", "cluster", "estimate", "effect", "blup",
                            "response", "outcome", "terms.scale"))
  requested_type <- type
  type <- switch(type,
    "marginal" = "terms",
    "effect"   = "estimate",
    "cluster"  = "location",
    "blup"     = "location",
    "outcome"  = "response",
    type  # default: keep as is
  )
  conditioning_depth <- .normalize_conditioning_depth(conditioning_depth)
  if (requested_type == "cluster") {
    if (conditioning_depth_specified && conditioning_depth != "cluster") {
      stop(
        "type = 'cluster' fixes conditioning_depth = 'cluster'.",
        call. = FALSE
      )
    }
    conditioning_depth <- "cluster"
  }
  if (requested_type == "blup") {
    if (conditioning_depth_specified && conditioning_depth != "estimate") {
      stop(
        "type = 'blup' fixes conditioning_depth = 'estimate'.",
        call. = FALSE
      )
    }
    conditioning_depth <- "estimate"
  }

  # input validation
  BayesTools::check_bool(as_measure, "as_measure")
  BayesTools::check_bool(bias_adjusted, "bias_adjusted")
  BayesTools::check_bool(conditional, "conditional")
  BayesTools::check_bool(quiet, "quiet")
  BayesTools::check_real(probs, "probs", lower = 0, upper = 1,
                         check_length = 0, allow_NULL = TRUE, allow_NA = FALSE)
  if (conditional && !.is_RoBMA(object)) {
    stop("'conditional' predictions are available only for RoBMA objects.",
         call. = FALSE)
  }

  is_brma_mv_object <- inherits(object, "brma.mv")
  is_random_object  <- .is_random(object)
  # check newdata: NULL or an explicit data.frame/list
  if (!is.null(newdata)) {
    if (!is.data.frame(newdata) && !is.list(newdata)) {
      stop("'newdata' must be NULL, TRUE, a data.frame, or a named list.", call. = FALSE)
    }
    newdata <- .prepare_newdata_as_data_frame(newdata)
  }

  if (type %in% c("terms", "terms.scale") &&
      conditioning_depth_specified && conditioning_depth != "marginal") {
    stop(
      "'conditioning_depth' is only available for type = 'estimate' or ",
      "type = 'response'.",
      call. = FALSE
    )
  }
  if (!is.null(newdata) && conditioning_depth != "marginal" &&
      type %in% c("location", "estimate", "response")) {
    stop(
      "Non-marginal predictions require fitted observation identities and ",
      "are currently available only with newdata = NULL.",
      call. = FALSE
    )
  }

  selected_latent <- .is_selected_latent_prediction(object, type, bias_adjusted)
  known_v_newdata_response <- .is_data_known_v(object[["data"]]) &&
    !is.null(newdata) && (type == "response" || selected_latent)
  known_V_new <- NULL
  if (!is.null(V_new)) {
    if (!known_v_newdata_response) {
      stop(
        "'V_new' is only available for known-V response or selected latent ",
        "predictions with explicit 'newdata'.",
        call. = FALSE
      )
    }
    newdata_frame <- .prepare_newdata_as_data_frame(newdata)
    known_V_new   <- .known_v_newdata_prepare(
      V_new,
      k = nrow(newdata_frame)
    )
    newdata <- .predict_known_v_newdata_add_vi(
      newdata = newdata_frame,
      V_new   = .known_v_diagonal(known_V_new),
      measure = .measure(object)
    )
  }

  # check incompatible options
  if (.is_data_known_v(object[["data"]]) && !is.null(newdata) &&
      (type == "response" || selected_latent) && is.null(known_V_new)) {
    stop(
      "Newdata response and selected latent predictions for known-V models require ",
      "a supplied 'V_new' sampling covariance matrix.",
      call. = FALSE
    )
  }
  if (is_brma_mv_object &&
      !is.null(newdata) &&
      type %in% c("estimate", "response") &&
      .data_has_marginalized_known_group_covariance(object[["data"]])) {
    stop(
      "Explicit prediction rows are not available for marginalized known-R ",
      "blocks because their row multipliers are tied to the fitted layout. ",
      "Support for a supplied 'R_new' is deferred.",
      call. = FALSE
    )
  }

  ### types of predictions
  # terms:       fixed location
  # location:    conditional location mean selected by conditioning depth
  # terms.scale: fitted heterogeneity parameters
  # estimate:    latent true-effect draws selected by conditioning depth
  # response:    estimate target plus outcome sampling variability

  ### dispatch between prediction on the current data vs. new data
  if (is.null(newdata)) {

    # existing data are used
    same_data <- TRUE
    new_data  <- object[["data"]]

  } else {

    # prepare newdata using the same settings as the original fit
    same_data <- FALSE
    new_data  <- .prepare_newdata(
      object        = object,
      newdata       = newdata,
      type          = type,
      bias_adjusted  = bias_adjusted,
      include_scale  = type != "terms",
      include_random = is_random_object && is_brma_mv_object &&
        type %in% c("estimate", "response", "terms.scale"),
      bias_exempt    = dots[[".bias_exempt"]]
    )

  }

  ### extract priors and structural information about the model
  priors             <- object[["priors"]]
  is_mods            <- .is_mods(object)
  is_multilevel      <- .is_multilevel(object)
  is_scale           <- .is_scale(object)
  is_random          <- is_random_object
  is_PET             <- .is_PET(object)
  is_PEESE           <- .is_PEESE(object)
  is_weightfunction  <- .is_weightfunction(object)
  is_joint_selection <- .is_data_joint_selection(object[["data"]])
  is_weights         <- .is_weights(object)
  is_known_v         <- .is_data_known_v(new_data) || !is.null(known_V_new)
  outcome_type       <- .outcome_type(object)
  effect_direction   <- .effect_direction(object)

  if (type == "response" && outcome_type == "norm" && is_known_v &&
      is_weightfunction && !is_joint_selection && !bias_adjusted) {
    stop(
      "Bias-unadjusted response predictions for known-V weightfunction ",
      "models are not supported because selected-normal sampling does not ",
      "support known-V covariance.",
      call. = FALSE
    )
  }

  if (conditioning_depth == "cluster" && !is_multilevel) {
    if (requested_type == "cluster") {
      stop(
        "type = 'cluster' is only available for multilevel (3-level) models. ",
        "Use type = 'terms' for non-multilevel models.",
        call. = FALSE
      )
    }
    stop(
      "conditioning_depth = 'cluster' is only available for specialized ",
      "multilevel models fitted with 'cluster'.",
      call. = FALSE
    )
  }
  if (conditioning_depth == "cluster" && is_brma_mv_object && is_random_object) {
    stop(
      "conditioning_depth = 'cluster' is unavailable for brma.mv() ",
      "random-formula models because their hierarchy need not define one ",
      "distinguished cluster level.",
      call. = FALSE
    )
  }

  posterior_samples <- .get_posterior_samples(object[["fit"]], dots[[".posterior_samples"]])
  effect_transform  <- .effect_output_setup(
    object         = object,
    output_measure = output_measure,
    transform      = transform
  )

  if (type == "terms.scale" && .effect_output_requested(effect_transform)) {
    stop(
      "'output_measure' and 'transform' are only available for effect-size ",
      "predictions, not for type = 'terms.scale'.",
      call. = FALSE
    )
  }
  if (type == "response" && !isTRUE(as_measure) &&
      .effect_output_requested(effect_transform)) {
    stop(
      "'output_measure' and 'transform' require type = 'response' predictions ",
      "to be returned as effect-size measures (as_measure = TRUE).",
      call. = FALSE
    )
  }

  ### extract outcome data for convenience
  outcome_data <- new_data[["outcome"]]

  # outcome dimensions
  K_original <- nrow(outcome_data)
  K          <- K_original

  ### extract MCMC chain info for brma_samples construction
  chain_info <- .brma_samples_chain_info(
    fit       = object[["fit"]],
    n_samples = nrow(posterior_samples)
  )
  n_chains <- chain_info[["n_chains"]]
  n_iter   <- chain_info[["n_iter"]]

  random_mv <- is_brma_mv_object && is_random

  list(
    object              = object,
    raw_newdata         = newdata,
    type                = type,
    requested_type      = requested_type,
    conditioning_depth  = conditioning_depth,
    as_measure          = as_measure,
    probs               = probs,
    bias_adjusted       = bias_adjusted,
    quiet               = quiet,
    conditional         = conditional,
    same_data           = same_data,
    new_data            = new_data,
    known_V_new         = known_V_new,
    priors              = priors,
    is_mods             = is_mods,
    is_multilevel       = is_multilevel,
    is_scale            = is_scale,
    is_random           = is_random,
    is_PET              = is_PET,
    is_PEESE            = is_PEESE,
    is_weightfunction   = is_weightfunction,
    is_joint_selection  = is_joint_selection,
    is_weights          = is_weights,
    is_known_v          = is_known_v,
    outcome_type        = outcome_type,
    effect_direction    = effect_direction,
    posterior_samples   = posterior_samples,
    effect_transform    = effect_transform,
    outcome_data        = outcome_data,
    K_original          = K_original,
    K                   = K,
    n_chains            = n_chains,
    n_iter              = n_iter,
    random_mv           = random_mv
  )
}


.predict_brma_finalize <- function(
    context, samples, title, parameters, effect = TRUE) {

  if (isTRUE(context[["return_raw_samples"]])) {
    return(list(samples = samples, title = title, parameters = parameters, effect = effect))
  }
  constructor <- if (effect) .new_effect_brma_samples else .new_brma_samples
  component <- switch(
    context[["type"]],
    terms       = "location",
    terms.scale = "scale",
    location    = "location",
    estimate    = "estimate",
    response    = "response",
    "result"
  )
  arguments   <- list(
    samples   = samples,
    n_chains  = context[["n_chains"]],
    n_iter    = context[["n_iter"]],
    title     = title,
    component = component,
    probs     = context[["probs"]],
    data      = context[["new_data"]]
  )
  if (effect) {
    arguments[["effect_transform"]] <- context[["effect_transform"]]
  }
  out <- do.call(constructor, arguments)
  out <- .predict_brma_attach_mv_metadata(
    samples            = out,
    object             = context[["object"]],
    type               = context[["type"]],
    conditioning_depth = context[["conditioning_depth"]],
    same_data          = context[["same_data"]],
    random_mv          = context[["random_mv"]],
    known_V_new        = context[["known_V_new"]]
  )

  out <- .condition_prediction_samples(
    object            = context[["object"]],
    samples           = out,
    conditional       = context[["conditional"]],
    parameters        = parameters,
    posterior_samples = context[["posterior_samples"]],
    quiet             = context[["quiet"]]
  )
  if (isTRUE(context[["is_joint_selection"]])) {
    selected <- !context[["bias_adjusted"]] && context[["type"]] %in% c("estimate", "response")
    event <- if (context[["type"]] == "terms") {
      "fixed_location"
    } else if (context[["conditioning_depth"]] == "estimate") {
      if (context[["type"]] == "response") "fitted_truth_replication" else "fitted_latent_posterior"
    } else if (selected) "new_publication" else "before_selection"
    attr(out, "RoBMA_target") <- c(.selection_postfit_target_metadata(context[["object"]][["data"]]), list(
      quantity = context[["type"]], conditioning_depth = context[["conditioning_depth"]],
      population = if (event == "fitted_latent_posterior") "fitted_posterior" else
        if (selected) "selected" else "unselected",
      event = event
    ))
    target <- attr(out, "RoBMA_target")
    target[["latent_augmentation"]] <- .prediction_latent_augmentation_metadata(context)
    attr(out, "RoBMA_target") <- target
  }
  out
}


.predict_brma_terms <- function(context) {

  object            <- context[["object"]]
  new_data          <- context[["new_data"]]
  priors            <- context[["priors"]]
  posterior_samples <- context[["posterior_samples"]]
  K                 <- context[["K"]]

  mu_samples <- .evaluate.brma.mu(
    fit               = .object_formula_fit(object),
    outcome_data      = context[["outcome_data"]],
    mods_data         = new_data[["mods"]],
    mods_formula      = if (context[["is_mods"]]) {
      .create_fit_formula_list(data = new_data, "mods")
    } else {
      NULL
    },
    mods_priors       = if (context[["is_random"]]) {
      priors[["location"]]
    } else {
      priors[["mods"]]
    },
    is_mods           = context[["is_mods"]],
    is_PET            = context[["is_PET"]],
    is_PEESE          = context[["is_PEESE"]],
    effect_direction  = context[["effect_direction"]],
    bias_adjusted     = context[["bias_adjusted"]],
    K                 = context[["K_original"]],
    posterior_samples = posterior_samples,
    priors            = priors
  )
  colnames(mu_samples) <- paste0("mu[", seq_len(K), "]")

  .predict_brma_finalize(
    context    = context,
    samples    = mu_samples,
    title      = "Location Term Posterior Prediction:",
    parameters = .conditional_effect_parameters(object)
  )
}


.predict_brma_scale_state <- function(context) {

  posterior_samples <- context[["posterior_samples"]]
  K                  <- context[["K_original"]]
  if (context[["random_mv"]]) {
    return(list(
      within  = matrix(0, nrow = nrow(posterior_samples), ncol = K),
      between = matrix(0, nrow = nrow(posterior_samples), ncol = K)
    ))
  }

  new_data <- context[["new_data"]]
  priors   <- context[["priors"]]
  result   <- .evaluate.brma.tau(
    fit               = .object_formula_fit(context[["object"]]),
    scale_data        = new_data[["scale"]],
    scale_formula     = if (context[["is_scale"]]) {
      .create_fit_formula_list(data = new_data, "scale")
    } else {
      NULL
    },
    scale_priors      = priors[["scale"]],
    is_scale          = context[["is_scale"]],
    is_multilevel     = context[["is_multilevel"]],
    is_random         = .is_random(context[["object"]]),
    K                 = K,
    posterior_samples = posterior_samples,
    fixed_tau         = .fixed_tau_prior_value(priors),
    fixed_rho         = .fixed_rho_prior_value(priors)
  )

  list(
    within  = result[["tau_within"]],
    between = result[["tau_between"]]
  )
}


.predict_brma_scale <- function(context, scale_state) {

  object            <- context[["object"]]
  new_data          <- context[["new_data"]]
  posterior_samples <- context[["posterior_samples"]]
  if (context[["random_mv"]]) {
    scale_samples <- .brma_mv_random_heterogeneity_components(
      object                         = object,
      posterior_samples              = posterior_samples,
      K                              = context[["K_original"]],
      data                           = new_data,
      new_levels                     = if (context[["same_data"]]) NULL else "sample",
      include_known_group_covariance = TRUE
    )
    scale_samples <- .predict_brma_random_scale_components(
      object        = object,
      scale_samples = scale_samples
    )
    scale_samples <- lapply(scale_samples, function(samples) {
      colnames(samples) <- paste0("tau[", seq_len(ncol(samples)), "]")
      samples
    })
    out <- lapply(names(scale_samples), function(component) {
      .new_brma_samples(
        samples   = scale_samples[[component]],
        n_chains  = context[["n_chains"]],
        n_iter    = context[["n_iter"]],
        title     = paste0("Scale Term Posterior Prediction (", component, "):"),
        component = paste("scale", component, sep = "/"),
        probs     = context[["probs"]],
        data      = new_data
      )
    })
    names(out) <- names(scale_samples)
    out <- .predict_brma_attach_mv_metadata(
      samples            = out,
      object             = object,
      type               = context[["type"]],
      conditioning_depth = context[["conditioning_depth"]],
      same_data          = context[["same_data"]],
      random_mv          = TRUE,
      known_V_new        = context[["known_V_new"]]
    )
    out <- .new_brma_samples_list(out)
    if (!context[["conditional"]]) {
      return(out)
    }

    inclusion_parameters <- .random_component_conditioning_parameters(
      object     = object,
      components = names(out)
    )
    conditioned <- lapply(names(out), function(component) {
      .condition_prediction_samples(
        object            = object,
        samples           = out[[component]],
        conditional       = TRUE,
        parameters        = inclusion_parameters[[component]],
        posterior_samples = posterior_samples,
        quiet             = context[["quiet"]]
      )
    })
    names(conditioned) <- names(out)
    conditioned <- .new_brma_samples_list(conditioned)
    metadata <- attr(out, "brma_mv_prediction_target", exact = TRUE)
    if (!is.null(metadata)) {
      attr(conditioned, "brma_mv_prediction_target") <- metadata
    }
    return(conditioned)
  }

  tau_samples <- .root_sum_squares(
    scale_state[["within"]],
    scale_state[["between"]]
  )
  colnames(tau_samples) <- paste0("tau[", seq_len(context[["K"]]), "]")
  .predict_brma_finalize(
    context    = context,
    samples    = tau_samples,
    title      = "Scale Term Posterior Prediction:",
    parameters = .conditional_heterogeneity_parameters(object),
    effect     = FALSE
  )
}


.predict_brma_location_state <- function(context, scale_state) {

  object              <- context[["object"]]
  conditioning_depth  <- context[["conditioning_depth"]]
  same_data           <- context[["same_data"]]
  new_data            <- context[["new_data"]]
  known_V_new         <- context[["known_V_new"]]
  priors              <- context[["priors"]]
  is_mods             <- context[["is_mods"]]
  is_multilevel       <- context[["is_multilevel"]]
  is_random           <- context[["is_random"]]
  is_PET              <- context[["is_PET"]]
  is_PEESE            <- context[["is_PEESE"]]
  is_weightfunction   <- context[["is_weightfunction"]]
  is_joint_selection  <- isTRUE(context[["is_joint_selection"]])
  is_weights          <- context[["is_weights"]]
  is_known_v          <- context[["is_known_v"]]
  outcome_type        <- context[["outcome_type"]]
  effect_direction    <- context[["effect_direction"]]
  posterior_samples   <- context[["posterior_samples"]]
  outcome_data        <- context[["outcome_data"]]
  K_original          <- context[["K_original"]]
  K                   <- context[["K"]]
  random_mv           <- context[["random_mv"]]
  bias_adjusted       <- context[["bias_adjusted"]]
  tau_within_samples  <- scale_state[["within"]]
  tau_between_samples <- scale_state[["between"]]

  fixed_mu <- .evaluate.brma.mu(
    fit               = .object_formula_fit(object),
    outcome_data      = outcome_data,
    mods_data         = new_data[["mods"]],
    mods_formula      = if (is_mods) {
      .create_fit_formula_list(data = new_data, "mods")
    } else {
      NULL
    },
    mods_priors       = if (is_random) priors[["location"]] else priors[["mods"]],
    is_mods           = is_mods,
    is_PET            = is_PET,
    is_PEESE          = is_PEESE,
    effect_direction  = effect_direction,
    bias_adjusted     = bias_adjusted,
    K                 = K_original,
    posterior_samples = posterior_samples,
    priors            = priors
  )

  blup_vi <- NULL
  if (outcome_type == "norm") {
    blup_vi <- outcome_data[["sei"]]^2
    if (!is.null(known_V_new)) {
      blup_vi <- .known_v_residual_variance(known_V_new)
    } else if (is_known_v) {
      blup_vi <- .data_known_v_data(new_data)[["residual_variance"]]
    }
    if (is_weights) {
      blup_vi <- blup_vi / outcome_data[["weights"]]
    }
  }

  blup_bias_offset <- NULL
  if (outcome_type == "norm" && same_data && bias_adjusted &&
      (is_PET || is_PEESE)) {
    blup_bias_offset <- .evaluate.brma.bias_offset(
      fit               = object[["fit"]],
      outcome_data      = outcome_data,
      is_PET            = is_PET,
      is_PEESE          = is_PEESE,
      effect_direction  = effect_direction,
      K                 = K,
      posterior_samples = posterior_samples,
      priors            = priors
    )
  }

  if (is_joint_selection && same_data &&
      conditioning_depth %in% c("cluster", "estimate")) {
    parts <- .predict_joint_selection_gaussian_parts(
      object = object, data = new_data, posterior_samples = posterior_samples,
      fixed_mu = fixed_mu, within = tau_within_samples,
      between = tau_between_samples, fitted_context = TRUE,
      bias_offset = blup_bias_offset
    )
    cluster_mu <- fixed_mu
    if (is_multilevel && conditioning_depth == "cluster") {
      if (!is.null(parts[["posterior_sources"]])) {
        cluster_sources <- if (context[["type"]] == "location") {
          parts[["posterior_source_means"]]
        } else parts[["posterior_sources"]]
        cluster_mu <- fixed_mu + cluster_sources[["cluster"]]
      } else if (.selection_retains_other_random(object[["data"]])) {
        cluster_mu <- fixed_mu + parts[["random_mean"]] - parts[["estimate_mean"]]
      } else {
        cluster_parts <- parts
        S_draws <- nrow(posterior_samples)
        between <- matrix(tau_between_samples, S_draws, K)
        within <- matrix(tau_within_samples, S_draws, K)
        cluster_blocks <- unname(lapply(
          split(seq_len(K), outcome_data[["cluster"]]), as.integer
        ))
        cluster_parts[["random_covariance"]] <- .block_covariance(
          blocks = cluster_blocks,
          values = lapply(cluster_blocks, function(rows) {
            n     <- length(rows)
            value <- array(0, dim = c(S_draws, n, n))
            for (column in seq_len(n)) {
              for (row in seq_len(n)) {
                value[, row, column] <-
                  between[, rows[[row]]] * between[, rows[[column]]]
              }
            }
            value
          }),
          S = S_draws, K = K
        )
        cluster_parts[["latent_means"]] <- fixed_mu
        if (.selection_integrates_estimate(object[["data"]])) {
          cluster_parts[["sampling_covariance"]] <- .block_covariance_add_diagonal(
            cluster_parts[["sampling_covariance"]], within^2
          )
          # The augmented blocks own the conditioning noise; the original
          # fixed sampling matrix no longer represents that covariance.
          cluster_parts[["sampling_covariance_matrix"]] <- NULL
        }
        cluster_mu <- .predict_joint_selection_source_posterior(
          cluster_parts, outcome_data[["yi"]],
          draw = conditioning_depth == "cluster" && context[["type"]] != "location"
        )
      }
    }
    mu_samples <- if (conditioning_depth == "cluster") {
      cluster_mu
    } else if (context[["type"]] == "location") {
      .predict_joint_selection_source_posterior(parts, outcome_data[["yi"]], draw = FALSE)
    } else {
      cluster_mu
    }
    return(list(
      mu = mu_samples, fixed_mu = fixed_mu, cluster_mu = cluster_mu,
      blup_vi = blup_vi, blup_bias_offset = blup_bias_offset,
      multilevel_blup = NULL, use_known_v_blup = FALSE,
      selection_parts = parts
    ))
  }

  mu_samples       <- fixed_mu
  cluster_mu       <- fixed_mu
  multilevel_blup  <- NULL
  use_known_v_blup <- outcome_type == "norm" && same_data && is_known_v &&
    !random_mv

  needs_sampled_cluster <- is_multilevel &&
    ((conditioning_depth == "cluster" && !is_joint_selection) ||
     (conditioning_depth == "estimate" &&
      (outcome_type != "norm" ||
       (is_weightfunction && !is_joint_selection))))
  if (needs_sampled_cluster) {
    cluster_contribution <- .evaluate.brma.cluster_effects(
      fit               = object[["fit"]],
      tau_between       = tau_between_samples,
      cluster           = outcome_data[["cluster"]],
      same_data         = TRUE,
      effect_direction  = effect_direction,
      posterior_samples = posterior_samples
    )
    cluster_mu <- fixed_mu + cluster_contribution
  }
  if (conditioning_depth == "cluster") {
    mu_samples <- cluster_mu
  }

  if (conditioning_depth == "estimate") {
    if (outcome_type == "norm" && context[["type"]] != "location") {
      mu_samples <- cluster_mu
    } else if (random_mv && outcome_type == "norm" && same_data && is_known_v) {
      random_blup <- .predict_brma_mv_random_posterior(
        object            = object,
        mu_samples        = fixed_mu,
        posterior_samples = posterior_samples,
        bias_offset       = blup_bias_offset,
        type              = "mean"
      )
      mu_samples <- fixed_mu + random_blup
    } else if (is_multilevel && outcome_type == "norm" && same_data &&
               !is_weightfunction) {
      if (is.null(multilevel_blup)) {
        multilevel_blup <- .evaluate.brma.multilevel_blup.norm(
          mu_samples  = fixed_mu,
          tau_within  = tau_within_samples,
          tau_between = tau_between_samples,
          yi          = outcome_data[["yi"]],
          vi          = blup_vi,
          cluster     = outcome_data[["cluster"]],
          bias_offset = blup_bias_offset
        )
      }
      mu_samples <- fixed_mu + multilevel_blup[["total"]]
    } else {
      mu_samples <- cluster_mu

      if (outcome_type == "norm" && use_known_v_blup) {
        mu_samples <- .evaluate.brma.known_v_blup.norm(
          mu_samples  = mu_samples,
          tau_within  = tau_within_samples,
          yi          = outcome_data[["yi"]],
          known_V     = .data_known_v_data(new_data),
          bias_offset = blup_bias_offset
        )
      } else if (outcome_type == "norm") {
        mu_samples <- .evaluate.brma.true_effects.norm(
          mu_samples  = mu_samples,
          tau_within  = tau_within_samples,
          yi          = outcome_data[["yi"]],
          sei         = sqrt(blup_vi),
          same_data   = TRUE,
          bias_offset = blup_bias_offset
        )
      } else {
        mu_samples <- .evaluate.brma.true_effects.glmm(
          fit               = object[["fit"]],
          mu_samples        = mu_samples,
          tau_within        = tau_within_samples,
          same_data         = TRUE,
          K                 = K,
          posterior_samples = posterior_samples
        )
      }
    }
  }


  list(
    mu               = mu_samples,
    fixed_mu          = fixed_mu,
    cluster_mu        = cluster_mu,
    blup_vi          = blup_vi,
    blup_bias_offset = blup_bias_offset,
    multilevel_blup  = multilevel_blup,
    use_known_v_blup = use_known_v_blup
  )
}


.predict_brma_estimate <- function(context, location_state, scale_state) {

  true_effects_samples <- .predict_brma_estimate_draws(
    context        = context,
    location_state = location_state,
    scale_state    = scale_state
  )
  colnames(true_effects_samples) <- paste0(
    "theta[", seq_len(context[["K"]]), "]"
  )

  .predict_brma_finalize(
    context    = context,
    samples    = true_effects_samples,
    title      = "True Effect Posterior Prediction:",
    parameters = .conditional_effect_parameters(context[["object"]])
  )
}


.predict_brma_random_scale_components <- function(object, scale_samples) {

  terms <- .fitted_formula_design(
    object,
    "mu",
    required = TRUE
  )[["random_effects"]]
  block_names <- vapply(terms, `[[`, character(1), "block_name")
  if (!identical(names(scale_samples), block_names)) {
    stop(
      "Random-effect scale components do not match the fitted formula metadata.",
      call. = FALSE
    )
  }
  component_names   <- vapply(terms, `[[`, character(1), "component")
  component_visible <- vapply(terms, function(term) {
    visible <- term[["component_visible"]]
    if (!is.logical(visible) || length(visible) != 1L || is.na(visible)) {
      stop(
        "Random-effect component visibility is unavailable in the fitted formula metadata.",
        call. = FALSE
      )
    }
    visible
  }, logical(1))
  if (anyNA(component_names) || any(!nzchar(component_names))) {
    stop(
      "Random-effect scale component names are unavailable in the fitted formula metadata.",
      call. = FALSE
    )
  }

  display_names <- ifelse(component_visible, component_names, block_names)
  components <- unique(display_names)
  out <- lapply(components, function(component) {
    block_index <- which(display_names == component)
    if (length(block_index) == 1L) {
      return(scale_samples[[block_index]])
    }
    variance <- Reduce(
      `+`,
      lapply(scale_samples[block_index], function(samples) samples^2)
    )
    sqrt(variance)
  })
  names(out) <- components

  return(out)
}


.predict_brma_estimate_draws <- function(context, location_state, scale_state) {

  object               <- context[["object"]]
  conditioning_depth   <- context[["conditioning_depth"]]
  new_data             <- context[["new_data"]]
  outcome_data         <- context[["outcome_data"]]
  outcome_type         <- context[["outcome_type"]]
  posterior_samples    <- context[["posterior_samples"]]
  K                    <- context[["K"]]
  random_mv            <- context[["random_mv"]]
  mu_samples           <- location_state[["mu"]]
  fixed_mu             <- location_state[["fixed_mu"]]
  blup_vi              <- location_state[["blup_vi"]]
  blup_bias_offset     <- location_state[["blup_bias_offset"]]
  tau_within_samples   <- scale_state[["within"]]
  tau_between_samples  <- scale_state[["between"]]

  if (isTRUE(context[["is_joint_selection"]]) &&
      conditioning_depth == "estimate") {
    parts <- location_state[["selection_parts"]]
    if (is.null(parts)) {
      parts <- .predict_joint_selection_gaussian_parts(
        object = object, data = new_data, posterior_samples = posterior_samples,
        fixed_mu = fixed_mu, within = tau_within_samples,
        between = tau_between_samples, fitted_context = TRUE,
        bias_offset = blup_bias_offset
      )
    }
    return(.predict_joint_selection_source_posterior(
      parts, outcome_data[["yi"]], draw = TRUE
    ))
  }
  if (isTRUE(context[["is_joint_selection"]]) &&
      !context[["bias_adjusted"]] && conditioning_depth != "estimate") {
    parts <- .predict_joint_selection_response_setup(context, location_state, scale_state)
    y <- .outcome_rng.selnorm_mvn(
      mu_samples = parts[["means"]], covariance_samples = parts[["covariance"]],
      sei = outcome_data[["sei"]], selection_context = parts[["selection_context"]],
      dependency_blocks = parts[["dependency_blocks"]]
    )
    return(.predict_joint_selection_source_posterior(parts, y, draw = TRUE))
  }

  if (conditioning_depth == "marginal") {
    if (random_mv) {
      true_effects_samples <- fixed_mu +
        .predict_brma_mv_new_effect_random_draws(
          object            = object,
          data              = new_data,
          posterior_samples = posterior_samples
        )
    } else {
      effect_mean <- fixed_mu
      if (context[["is_multilevel"]]) {
        effect_mean <- effect_mean + .evaluate.brma.cluster_effects(
          fit               = object[["fit"]],
          tau_between       = tau_between_samples,
          cluster           = outcome_data[["cluster"]],
          same_data         = FALSE,
          effect_direction  = context[["effect_direction"]],
          posterior_samples = posterior_samples
        )
      }
      true_effects_samples <- if (outcome_type == "norm") {
        .evaluate.brma.true_effects.norm(
          mu_samples  = effect_mean,
          tau_within  = tau_within_samples,
          yi          = outcome_data[["yi"]],
          sei         = sqrt(blup_vi),
          same_data   = FALSE
        )
      } else {
        .evaluate.brma.true_effects.glmm(
          fit               = object[["fit"]],
          mu_samples        = effect_mean,
          tau_within        = tau_within_samples,
          same_data         = FALSE,
          K                 = K,
          posterior_samples = posterior_samples
        )
      }
    }
  } else if (conditioning_depth == "cluster") {
    true_effects_samples <- if (outcome_type == "norm") {
      .evaluate.brma.true_effects.norm(
        mu_samples  = mu_samples,
        tau_within  = tau_within_samples,
        yi          = outcome_data[["yi"]],
        sei         = sqrt(blup_vi),
        same_data   = FALSE
      )
    } else {
      .evaluate.brma.true_effects.glmm(
        fit               = object[["fit"]],
        mu_samples        = mu_samples,
        tau_within        = tau_within_samples,
        same_data         = FALSE,
        K                 = K,
        posterior_samples = posterior_samples
      )
    }
  } else if (outcome_type != "norm") {
    true_effects_samples <- mu_samples
  } else if (random_mv) {
    true_effects_samples <- fixed_mu +
      .predict_brma_mv_random_posterior(
        object            = object,
        mu_samples        = fixed_mu,
        posterior_samples = posterior_samples,
        bias_offset       = blup_bias_offset
      )
  } else if (context[["is_multilevel"]] && !context[["is_weightfunction"]]) {
    true_effects_samples <- fixed_mu +
      .evaluate.brma.multilevel_posterior.norm(
        mu_samples  = fixed_mu,
        tau_within  = tau_within_samples,
        tau_between = tau_between_samples,
        yi          = outcome_data[["yi"]],
        vi          = blup_vi,
        cluster     = outcome_data[["cluster"]],
        bias_offset = blup_bias_offset
      )
  } else if (context[["is_known_v"]]) {
    true_effects_samples <- .evaluate.brma.known_v_posterior.norm(
      mu_samples  = fixed_mu,
      tau_within  = tau_within_samples,
      yi          = outcome_data[["yi"]],
      known_V     = .data_known_v_data(new_data),
      bias_offset = blup_bias_offset
    )
  } else {
    true_effects_samples <- .evaluate.brma.true_effects_posterior.norm(
      mu_samples  = if (context[["is_multilevel"]]) mu_samples else fixed_mu,
      tau_within  = tau_within_samples,
      yi          = outcome_data[["yi"]],
      sei         = sqrt(blup_vi),
      bias_offset = blup_bias_offset
    )
  }

  return(true_effects_samples)
}


.predict_brma_response <- function(context, location_state, scale_state) {

  object             <- context[["object"]]
  as_measure         <- context[["as_measure"]]
  bias_adjusted      <- context[["bias_adjusted"]]
  conditioning_depth <- context[["conditioning_depth"]]
  new_data           <- context[["new_data"]]
  known_V_new        <- context[["known_V_new"]]
  priors             <- context[["priors"]]
  is_weightfunction  <- context[["is_weightfunction"]]
  is_joint_selection <- isTRUE(context[["is_joint_selection"]])
  is_known_v         <- context[["is_known_v"]]
  outcome_type       <- context[["outcome_type"]]
  posterior_samples  <- context[["posterior_samples"]]
  outcome_data       <- context[["outcome_data"]]
  K                  <- context[["K"]]
  mu_samples         <- location_state[["mu"]]
  tau_within_samples <- scale_state[["within"]]

  # different model types have different output structures
  if (is.element(outcome_type, c("bin", "pois"))) {

    true_effects_samples <- .predict_brma_estimate_draws(
      context        = context,
      location_state = location_state,
      scale_state    = scale_state
    )

    if (as_measure) {
      .check_glmm_response_as_measure(outcome_type, outcome_data)
    }

    if (outcome_type == "bin") {

      if (conditioning_depth == "estimate") {
        if (K != nrow(object[["data"]][["outcome"]])) {
          stop("Existing-data GLMM response prediction has inconsistent K.",
               call. = FALSE)
        }
        logit_baserate <- .evaluate.brma.baserate(
          fit               = object[["fit"]],
          K                 = K,
          posterior_samples = posterior_samples
        )
      } else {
        logit_baserate <- .evaluate.brma.baserate_newdata(
          prior_pi = priors[["outcome"]][["pi"]],
          S        = nrow(mu_samples),
          K        = K
        )
      }

      ### sample outcome using RNG helper
      outcome_samples <- .outcome_rng.binom(
        mu_samples     = true_effects_samples,
        logit_baserate = logit_baserate,
        n1i            = outcome_data[["n1i"]],
        n2i            = outcome_data[["n2i"]]
      )

    } else if (outcome_type == "pois") {

      if (conditioning_depth == "estimate") {
        if (K != nrow(object[["data"]][["outcome"]])) {
          stop("Existing-data GLMM response prediction has inconsistent K.",
               call. = FALSE)
        }
        log_phi <- .evaluate.brma.lograte(
          fit               = object[["fit"]],
          K                 = K,
          posterior_samples = posterior_samples
        )
      } else {
        log_phi <- .evaluate.brma.lograte_newdata(
          prior_phi = priors[["outcome"]][["phi"]],
          S         = nrow(mu_samples),
          K         = K
        )
      }

      ### sample outcome using RNG helper
      outcome_samples <- .outcome_rng.pois(
        mu_samples = true_effects_samples,
        log_phi    = log_phi,
        t1i        = outcome_data[["t1i"]],
        t2i        = outcome_data[["t2i"]]
      )

    }

    # convert to effect size measure if requested (default)
    if (as_measure) {
      outcome_samples <- .glmm_response_counts_to_measure(
        outcome_samples = outcome_samples,
        outcome_data    = outcome_data,
        outcome_type    = outcome_type
      )

    }


  } else if (outcome_type == "norm") {

    if (is_joint_selection && !bias_adjusted) {

      selected_response <- .predict_joint_selection_response_setup(
        context        = context,
        location_state = location_state,
        scale_state    = scale_state
      )
      selection_context <- selected_response[["selection_context"]]
      outcome_samples <- .outcome_rng.selnorm_mvn(
        mu_samples         = selected_response[["means"]],
        covariance_samples = selected_response[["covariance"]],
        sei                = outcome_data[["sei"]],
        selection_context  = selection_context,
        dependency_blocks  = selected_response[["dependency_blocks"]]
      )

    } else if (bias_adjusted || !is_weightfunction) {

      true_effects_samples <- .predict_brma_estimate_draws(
        context        = context,
        location_state = location_state,
        scale_state    = scale_state
      )

      zero_tau <- matrix(
        0,
        nrow = nrow(true_effects_samples),
        ncol = ncol(true_effects_samples)
      )
      if (is_known_v) {
        outcome_samples <- .outcome_rng.norm_known_v(
          mu_samples = true_effects_samples,
          tau_within = zero_tau,
          known_V    = if (!is.null(known_V_new)) known_V_new else .data_known_v_data(new_data)
        )
      } else {
        outcome_samples <- .outcome_rng.norm(
          mu_samples = true_effects_samples,
          tau_within = zero_tau,
          sei        = outcome_data[["sei"]]
        )
      }

    } else {

      response_mu  <- mu_samples
      response_tau <- tau_within_samples
      if (conditioning_depth == "marginal" && context[["is_multilevel"]]) {
        response_mu <- response_mu + .evaluate.brma.cluster_effects(
          fit               = object[["fit"]],
          tau_between       = scale_state[["between"]],
          cluster           = outcome_data[["cluster"]],
          same_data         = FALSE,
          effect_direction  = context[["effect_direction"]],
          posterior_samples = posterior_samples
        )
      }
      if (conditioning_depth == "estimate") {
        true_effects_samples <- .predict_brma_estimate_draws(
          context        = context,
          location_state = location_state,
          scale_state    = scale_state
        )
        response_mu  <- true_effects_samples
        response_tau <- matrix(
          0,
          nrow = nrow(true_effects_samples),
          ncol = ncol(true_effects_samples)
        )
      }

      selection_context <- .selection_context(
        object            = object,
        posterior_samples = posterior_samples,
        newdata           = new_data
      )

      outcome_samples <- .outcome_rng.selnorm(
        mu_samples        = response_mu,
        tau_within        = response_tau,
        sei               = outcome_data[["sei"]],
        selection_context = selection_context
      )

    }

    # rename samples
    colnames(outcome_samples) <- paste0("yi[", seq_len(K), "]")
  }

  return(.predict_brma_finalize(
    context    = context,
    samples    = outcome_samples,
    title      = if (is_joint_selection && conditioning_depth == "estimate") {
      "Fitted True-Effect Replication Posterior Prediction:"
    } else .response_prediction_title(outcome_type, as_measure),
    parameters = .conditional_effect_parameters(object),
    effect     = !is.element(outcome_type, c("bin", "pois")) || as_measure
  ))

}


.predict_brma_singleton_covariance_eligible <- function(context) {

  if (!isTRUE(context[["same_data"]]) || !is.null(context[["raw_newdata"]]) ||
      !isTRUE(context[["is_joint_selection"]]) ||
      !identical(context[["outcome_type"]], "norm") ||
      isTRUE(context[["is_random"]]) || isTRUE(context[["random_mv"]]) ||
      isTRUE(context[["is_multilevel"]]) || isTRUE(context[["is_scale"]]) ||
      isTRUE(context[["is_known_v"]]) || !is.null(context[["known_V_new"]])) return(FALSE)
  object <- context[["object"]]
  if (inherits(object, "brma.mv")) return(FALSE)
  data <- object[["data"]]
  model <- .data_selection_model(data)
  plan <- .data_selection_execution_plan(data)
  if (is.null(model) || is.null(plan) ||
      !.selection_integrates_estimate(data) || .selection_retains_sampling(data) ||
      .selection_retains_any_random(data) ||
      !identical(model[["known_sampling_variance"]], "integrate")) return(FALSE)
  active <- model[["branches"]][model[["active_branches"]]]
  if (!length(active) || !all(vapply(active, function(branch) {
    identical(branch[["weight_rule"]], "product")
  }, logical(1L)))) return(FALSE)
  sources <- model[["sources"]][["random"]]
  if (length(sources) != 1L || !identical(sources[[1L]][["role"]], "estimate") ||
      !identical(sources[[1L]][["retained"]], FALSE)) return(FALSE)
  K <- context[["K"]]
  if (length(plan[["row_blocks"]]) != K || !all(plan[["block_sizes"]] == 1L) ||
      !identical(unname(unlist(plan[["row_blocks"]], use.names = FALSE)), seq_len(K)) ||
      !is.null(plan[["random_covariance"]]) ||
      ncol(plan[["sampling"]][["loading"]]) != 0L ||
      length(plan[["sampling"]][["dense_rows"]]) != 0L) return(FALSE)
  variance <- tryCatch(.predict_brma_conditioning_variance(data), error = function(error) NULL)
  !is.null(variance) && length(variance) == K
}


.predict_brma_singleton_covariance_reserve <- function(S, K) {

  S <- as.double(S)
  K <- as.double(K)
  64 * K^2 + 16 * S * K + 2048 * K
}


.predict_brma_singleton_covariance_chunks <- function(S, K, max_bytes = NULL) {

  max_bytes <- .known_v_covariance_max_bytes(max_bytes)
  reserve <- .predict_brma_singleton_covariance_reserve(S, K)
  if (is.finite(max_bytes) && (!is.finite(reserve) || reserve >= max_bytes)) {
    stop("Singleton prediction fixed/output reserve exhausts the configured covariance budget before Gaussian-parts construction. ",
         "Increase option 'RoBMA.known_v_covariance_max_bytes'.",
         call. = FALSE)
  }
  .known_v_covariance_cells_chunk_indices(S, as.double(K),
    max_bytes = if (is.infinite(max_bytes)) max_bytes else (max_bytes - reserve) / 16)
}


.predict_brma_covariance_chunks <- function(context) {

  S <- nrow(context[["posterior_samples"]])
  K <- context[["K"]]
  if (.predict_brma_singleton_covariance_eligible(context)) {
    return(.predict_brma_singleton_covariance_chunks(S, K))
  }
  # Other covariance consumers retain their conservative dense charge.
  .known_v_covariance_chunk_indices(S, K, max_bytes = .known_v_covariance_max_bytes() / 4)
}


.predict_brma_conditioning_variance <- function(data) {

  variance <- data[["outcome"]][["sei"]]^2
  if (.is_data_weights(data)) variance <- variance / data[["outcome"]][["weights"]]
  if (any(!is.finite(variance) | variance <= 0)) {
    stop("Fitted Gaussian conditioning variance is numerically unavailable; ",
         "the represented sampling variance divided by likelihood weight must be positive and finite.",
         call. = FALSE)
  }
  return(variance)
}


.predict_joint_selection_gaussian_parts <- function(
    object, data, posterior_samples, fixed_mu, within, between,
    known_V_new = NULL, fitted_context = FALSE, draw_context = TRUE,
    bias_offset = NULL) {

  model <- .data_selection_model(object[["data"]])
  if (is.null(model)) {
    stop("Selected prediction requires bound selection-model metadata.",
         call. = FALSE)
  }
  S <- nrow(posterior_samples)
  K <- nrow(data[["outcome"]])
  zero <- matrix(0, S, K)
  if (is.null(bias_offset)) bias_offset <- zero
  if (fitted_context && draw_context && .selection_retains_sampling(object[["data"]])) {
    setup <- list(
      object = object, fit = object[["fit"]], data = object[["data"]],
      priors = object[["priors"]], posterior_samples = posterior_samples,
      S = S, K = K, mu = fixed_mu + bias_offset,
      tau_within = matrix(within, S, K), tau_between = matrix(between, S, K)
    )
    state <- .selection_conditioned_sampling_posterior(setup)
    sources <- state[["sources"]]
    source_means <- state[["source_means"]]
    observed <- matrix(data[["outcome"]][["yi"]], S, K, byrow = TRUE)
    latent_mean <- observed - state[["e"]] - bias_offset
    estimate_mean <- zero
    for (source in model[["sources"]][["random"]]) {
      if (identical(source[["role"]], "estimate")) {
        estimate_mean <- estimate_mean + sources[[source[["name"]]]]
      }
    }
    singleton_blocks <- .block_covariance_singleton_blocks(K)
    covariance <- .block_covariance_zero(S, K, singleton_blocks)
    return(list(
      means = observed,
      latent_means = latent_mean, random_mean = latent_mean - fixed_mu,
      estimate_mean = estimate_mean, sampling_mean = state[["e"]],
      random_covariance = covariance, sampling_covariance = covariance,
      covariance = covariance, context_covariance = NULL,
      sampling_dependency_blocks = singleton_blocks,
      dependency_blocks = singleton_blocks, full_dependency_blocks = singleton_blocks,
      posterior_sources = sources, posterior_source_means = source_means
    ))
  }
  random_mean <- zero
  estimate_mean <- zero
  # Every covariance below is block-diagonal by construction and no consumer
  # reads a cross-block element, so they are carried as block covariances
  # instead of dense S x K x K cubes.
  random_covariance <- .block_covariance_zero(S, K)
  random_diagonal <- NULL
  context_covariance <- if (draw_context) NULL else .block_covariance_zero(S, K)
  random_metadata <- list()
  cluster_covariance_blocks <- function(between) {
    blocks <- unname(lapply(
      split(seq_len(K), data[["outcome"]][["cluster"]]), as.integer
    ))
    .block_covariance(
      blocks = blocks,
      values = lapply(blocks, function(rows) {
        n     <- length(rows)
        value <- array(0, dim = c(S, n, n))
        for (column in seq_len(n)) {
          for (row in seq_len(n)) {
            value[, row, column] <- between[, rows[[row]]] * between[, rows[[column]]]
          }
        }
        value
      }),
      S = S, K = K
    )
  }
  if (.is_data_random(data)) {
    sources <- model[["sources"]][["random"]]
    retained <- vapply(sources, function(source) isTRUE(source[["retained"]]), logical(1L))
    block_names <- vapply(sources, `[[`, character(1L), "name")
    if (any(retained)) {
      if (draw_context) {
        random_mean <- .evaluate.brma.random_effects(
          fit = object[["fit"]], data = data, priors = object[["priors"]],
          posterior_samples = posterior_samples, same_data = fitted_context,
          formula_target = if (fitted_context) "conditional" else "marginal",
          blocks = block_names[retained], object = object
        )
      } else {
        context_result <- .brma_mv_random_effects_marginal_vcov(
          object = object, posterior_samples = posterior_samples,
          blocks = block_names[retained], data = data,
          new_levels = if (fitted_context) NULL else "sample"
        )
        context_covariance <- .block_covariance_from_array(
          context_result[["samples"]],
          .known_v_block_indices(BayesTools::random_effects_dependency_matrix(
            random_effects = context_result[["metadata"]][["blocks"]],
            n_rows = K, blocks = block_names[retained]
          ) * 1)
        )
        random_metadata <- context_result[["metadata"]][["blocks"]]
      }
    }
    if (any(!retained)) {
      # The population covariance is the same on the unchanged fitted design;
      # a marginal prediction still draws its retained context above. Explicit
      # new data keep the evaluator that owns new-level covariance semantics.
      same_design <- identical(data, object[["data"]]) && is.null(known_V_new)
      factors <- if (draw_context && (fitted_context || same_design)) {
        .selection_joint_random_factor_samples(list(
          fit = object[["fit"]], data = data, priors = object[["priors"]],
          posterior_samples = posterior_samples, S = S, K = K
        ))
      } else NULL
      if (!is.null(factors) && all(factors[["ranks"]] == 0L)) {
        random_diagonal <- factors[["diagonal"]]
        random_covariance <- .block_covariance_from_diagonal(random_diagonal)
      } else {
        random_result <- .brma_mv_random_effects_marginal_vcov(
          object = object, posterior_samples = posterior_samples,
          blocks = block_names[!retained], data = data,
          new_levels = if (fitted_context) NULL else "sample"
        )
        random_metadata <- c(random_metadata, random_result[["metadata"]][["blocks"]])
        random_covariance <- .block_covariance_from_array(
          random_result[["samples"]],
          .known_v_block_indices(BayesTools::random_effects_dependency_matrix(
            random_effects = random_metadata, n_rows = K,
            blocks = block_names[!retained]
          ) * 1)
        )
      }
    }
  } else {
    within <- matrix(within, S, K)
    if (.selection_retains_estimate(object[["data"]])) {
      if (draw_context) {
        estimate_mean <- .evaluate.brma.estimate_effects(
          fit = object[["fit"]], tau_within = within,
          same_data = fitted_context, K = K, posterior_samples = posterior_samples
        )
      } else {
        context_covariance <- .block_covariance_from_diagonal(within^2)
      }
    } else if (.selection_integrates_estimate(object[["data"]])) {
      random_covariance <- .block_covariance_from_diagonal(within^2)
    }
    if (.is_data_multilevel(data)) {
      between <- matrix(between, S, K)
      if (.selection_retains_other_random(object[["data"]])) {
        if (draw_context) {
          random_mean <- .evaluate.brma.cluster_effects(
            fit = object[["fit"]], tau_between = between,
            cluster = data[["outcome"]][["cluster"]], same_data = fitted_context,
            effect_direction = .data_effect_direction(object[["data"]]),
            posterior_samples = posterior_samples
          )
        } else {
          context_covariance <- .block_covariance_add(
            context_covariance, cluster_covariance_blocks(between)
          )
        }
      } else {
        random_covariance <- .block_covariance_add(
          random_covariance, cluster_covariance_blocks(between)
        )
      }
    }
  }
  random_mean <- random_mean + estimate_mean
  sampling_mean <- zero
  known_V <- if (is.null(known_V_new)) .data_known_v_data(data) else known_V_new
  full_sampling_covariance <- if (is.null(known_V)) {
    diag(data[["outcome"]][["sei"]]^2, K, K)
  } else .known_v_covariance_matrix(known_V)
  sampling_covariance <- full_sampling_covariance
  if (fitted_context && .is_data_weights(data)) {
    # Admitted nonunit weighted selection models have independent sampling.
    # Population response construction retains the raw covariance above.
    diag(sampling_covariance) <- .predict_brma_conditioning_variance(data)
  }
  retained_sampling <- identical(model[["known_sampling_variance"]], "condition")
  if (retained_sampling) {
    sampling_covariance <- matrix(0, K, K)
    if (!draw_context) {
      context_covariance <- .block_covariance_add(
        context_covariance,
        .block_covariance_from_matrix(full_sampling_covariance, S)
      )
    } else if (is.null(known_V)) {
      sampling_mean <- sweep(matrix(stats::rnorm(S * K), S, K),
        2L, data[["outcome"]][["sei"]], `*`)
    } else {
      sampling_mean <- .known_v_sampling_noise(known_V, S, K)
    }
  }
  sampling_dependency_blocks <- .known_v_block_indices((sampling_covariance != 0) * 1)
  adjacency <- sampling_covariance != 0
  if (.is_data_random(data) && is.null(random_diagonal)) {
    adjacency <- adjacency | BayesTools::random_effects_dependency_matrix(
      random_effects = random_metadata, n_rows = K,
      blocks = block_names[!retained]
    )
  } else if (.is_data_multilevel(data) &&
             !.selection_retains_other_random(object[["data"]])) {
    for (rows in split(seq_len(K), data[["outcome"]][["cluster"]])) {
      adjacency[rows, rows] <- TRUE
    }
  }
  full_adjacency <- adjacency
  if (!draw_context) {
    if (.is_data_random(data)) {
      full_adjacency <- full_adjacency | BayesTools::random_effects_dependency_matrix(
        random_effects = random_metadata, n_rows = K,
        blocks = block_names
      )
    } else if (.is_data_multilevel(data)) {
      for (rows in split(seq_len(K), data[["outcome"]][["cluster"]])) {
        full_adjacency[rows, rows] <- TRUE
      }
    }
    if (retained_sampling) {
      full_adjacency <- full_adjacency | full_sampling_covariance != 0
    }
  }
  sampling_covariance_matrix <- sampling_covariance
  # The sampling covariance does not vary over draws; it is stored once.
  sampling_covariance <- .block_covariance_from_matrix(
    sampling_covariance_matrix, S, sampling_dependency_blocks
  )
  list(
    means               = fixed_mu + random_mean + sampling_mean + bias_offset,
    latent_means        = fixed_mu + random_mean,
    random_mean         = random_mean,
    estimate_mean       = estimate_mean,
    sampling_mean       = sampling_mean,
    random_covariance   = random_covariance,
    random_diagonal     = random_diagonal,
    sampling_covariance = sampling_covariance,
    sampling_covariance_matrix = sampling_covariance_matrix,
    covariance          = .block_covariance_add(random_covariance, sampling_covariance),
    context_covariance  = context_covariance,
    sampling_dependency_blocks = sampling_dependency_blocks,
    dependency_blocks   = .known_v_block_indices(adjacency * 1),
    full_dependency_blocks = .known_v_block_indices(full_adjacency * 1)
  )
}


# The full observed selection weight cancels only for sources integrated before
# normalization. Retained context is already represented by its posterior draw.
.predict_joint_selection_source_posterior <- function(parts, y, draw = TRUE) {

  S <- nrow(parts[["means"]])
  K <- ncol(parts[["means"]])
  if (is.null(dim(y)) && length(y) != K) {
    stop("Selected latent outcomes must match their Gaussian means.", call. = FALSE)
  }
  y <- if (is.null(dim(y))) matrix(y, S, K, byrow = TRUE) else as.matrix(y)
  if (!identical(dim(y), c(S, K))) {
    stop("Selected latent outcomes must match their Gaussian means.", call. = FALSE)
  }
  if (.block_covariance_is_zero(parts[["random_covariance"]])) {
    return(parts[["latent_means"]])
  }
  # Once the complete sampling error is retained, the total true effect is
  # determined by the observed candidate, even for a singular random source.
  if (.block_covariance_is_zero(parts[["sampling_covariance"]])) {
    return(parts[["latent_means"]] + y - parts[["means"]])
  }
  blocks <- parts[["dependency_blocks"]]
  if (!is.null(blocks)) {
    .known_v_validate_dependency_blocks(blocks, K)
    diagonal <- parts[["random_diagonal"]]
    sampling_matrix <- parts[["sampling_covariance_matrix"]]
    if (!is.null(diagonal) && !is.null(sampling_matrix) &&
        identical(dim(diagonal), c(S, K)) && all(is.finite(diagonal)) &&
        all(diagonal >= 0) &&
        all(rowSums(diagonal == 0) == K | rowSums(diagonal > 0) == K)) {
      random <- sampling <- matrix(0, S, K)
      if (draw) {
        random <- matrix(stats::rnorm(S * K), S, K, byrow = TRUE) * sqrt(diagonal)
        sampling <- .outcome_rng.norm_known_v_covariance(sampling, sampling_matrix)
      }
      residual <- y - parts[["means"]] - random - sampling
      active <- rowSums(diagonal > 0) > 0L
      precision_residual <- .marglik_covariance_plan_precision_residual_batch(
        cache                    = NULL,
        y                        = numeric(K),
        means                    = -residual[active, , drop = FALSE],
        sampling_covariance      = sampling_matrix,
        random_covariance_plans  = list(),
        random_covariance_states = rep(list(list()), sum(active)),
        block_indices            = blocks,
        extra_variances          = diagonal[active, , drop = FALSE]
      )
      random[active, ] <- random[active, , drop = FALSE] +
        diagonal[active, , drop = FALSE] * precision_residual
      return(parts[["latent_means"]] + random)
    }
    source_names <- c("random_covariance", "sampling_covariance", "covariance")
    if (all(lengths(blocks) == 1L) && all(vapply(source_names, function(source) {
      identical(.block_covariance_dim(parts[[source]]), c(S, K, K))
    }, logical(1L)))) {
      variances <- lapply(source_names, function(source) {
        .block_covariance_diag_matrix(parts[[source]])
      })
      random_variance   <- variances[[1L]]
      sampling_variance <- variances[[2L]]
      total_variance    <- variances[[3L]]
      zero_random       <- rowSums(random_variance == 0) == K
      zero_sampling     <- rowSums(sampling_variance == 0) == K
      # Mixed semidefinite sources retain the existing spectral policy.
      if (all(is.finite(random_variance)) && all(is.finite(sampling_variance)) &&
          all(zero_random | rowSums(random_variance > 0) == K) &&
          all(zero_sampling | rowSums(sampling_variance > 0) == K)) {
        random <- sampling <- matrix(0, S, K)
        if (draw) {
          # Preserve the existing row-wise random phase, then sampling phase.
          random <- matrix(stats::rnorm(S * K), S, K, byrow = TRUE) *
            sqrt(random_variance)
          sampling <- matrix(stats::rnorm(S * K), S, K, byrow = TRUE) *
            sqrt(sampling_variance)
        }
        active <- !zero_random
        variance <- total_variance[active, , drop = FALSE]
        if (any(!is.finite(variance)) || any(variance <= 0)) {
          stop("Selected latent posterior covariance must be positive definite.", call. = FALSE)
        }
        residual <- y - parts[["means"]] - random - sampling
        random[active, ] <- random[active, , drop = FALSE] +
          random_variance[active, , drop = FALSE] *
          (residual[active, , drop = FALSE] / variance)
        return(parts[["latent_means"]] + random)
      }
    }
  }
  random <- sampling <- matrix(0, S, K)
  if (draw) {
    random <- .outcome_rng.norm_known_v_covariance(random, parts[["random_covariance"]])
    sampling <- .outcome_rng.norm_known_v_covariance(sampling, parts[["sampling_covariance"]])
  }
  residual <- y - parts[["means"]] - random - sampling
  # Larger safely PD blocks use the block solve; small whole matrices,
  # uncertainty and unexpected failure retain assembled Cholesky/refusal.
  zero_random <- .block_covariance_zero_draws(parts[["random_covariance"]])
  solve_cache <- if (.block_covariance_use_guarded_execution(parts[["covariance"]], "solve")) {
    .block_covariance_guard_cache(parts[["covariance"]], factors = FALSE, pd_only = TRUE)
  } else NULL
  for (s in seq_len(S)) {
    if (zero_random[[s]]) next
    precision_residual <- .block_covariance_guarded_chol_solve(
      parts[["covariance"]], s, residual[s, ], solve_cache)
    random[s, ] <- random[s, ] +
      .block_covariance_matvec(parts[["random_covariance"]], s, precision_residual)
  }
  parts[["latent_means"]] + random
}


.predict_joint_selection_groups <- function(context) {

  model <- .data_selection_model(context[["object"]][["data"]])
  if (context[["same_data"]]) return(model[["groups"]][["row_blocks"]])
  known_V <- context[["known_V_new"]]
  prediction_data <- .prepare_newdata_as_data_frame(context[["raw_newdata"]])
  groups <- lapply(model[["branches"]][model[["active_branches"]]], function(branch) {
    group <- branch[["group"]]
    if (identical(branch[["weight_rule"]], "best") && !is.null(group) &&
        !group %in% names(prediction_data)) {
      stop("The 'newdata' must contain the publication-group column '", group,
           "' required by 'weight_rule = \"best\"'.", call. = FALSE)
    }
    .selection_bind_groups(
      model = branch, row_index = seq_len(context[["K"]]),
      input_data = prediction_data,
      cluster = context[["outcome_data"]][["cluster"]],
      allow_singletons = !isTRUE(model[["applicability"]][["other_random_effects"]]) &&
        (is.null(known_V) || !length(.known_v_correlated_blocks(known_V)))
    )
  })
  best <- vapply(model[["branches"]][model[["active_branches"]]], function(branch) {
    identical(branch[["weight_rule"]], "best")
  }, logical(1L))
  publication_groups <- if (any(best)) groups[best] else groups[1L]
  if (!length(publication_groups) || any(vapply(publication_groups, function(group) {
    !identical(group[["group_index"]], publication_groups[[1L]][["group_index"]])
  }, logical(1L)))) {
    stop("Selected best-weight prediction requires one common publication partition.", call. = FALSE)
  }
  publication_groups[[1L]][["row_blocks"]]
}


.predict_joint_selection_response_setup <- function(
    context, location_state, scale_state) {

  parts <- .predict_joint_selection_gaussian_parts(
    object = context[["object"]], data = context[["new_data"]],
    posterior_samples = context[["posterior_samples"]],
    fixed_mu = location_state[["fixed_mu"]],
    within = scale_state[["within"]], between = scale_state[["between"]],
    known_V_new = context[["known_V_new"]], fitted_context = FALSE
  )
  S <- nrow(parts[["means"]])
  K <- ncol(parts[["means"]])
  depth <- context[["conditioning_depth"]]
  if (depth == "estimate") {
    # A new selected response conditional on a fitted true-effect draw is a
    # replication target; it does not complete the original publication event.
    truth <- .predict_brma_estimate_draws(context, location_state, scale_state)
    parts[["latent_means"]] <- truth
    parts[["means"]] <- truth + parts[["sampling_mean"]]
    parts[["random_covariance"]] <- .block_covariance_zero(S, K)
    parts[["covariance"]] <- parts[["sampling_covariance"]]
    parts[["dependency_blocks"]] <- parts[["sampling_dependency_blocks"]]
  } else if (depth == "cluster") {
    parts[["latent_means"]] <- location_state[["mu"]] + parts[["estimate_mean"]]
    parts[["means"]] <- parts[["latent_means"]] + parts[["sampling_mean"]]
    parts[["random_covariance"]] <- if (
      .selection_integrates_estimate(context[["object"]][["data"]])) {
      .block_covariance_from_diagonal(matrix(scale_state[["within"]], S, K)^2)
    } else {
      .block_covariance_zero(S, K)
    }
    parts[["covariance"]] <- .block_covariance_add(
      parts[["random_covariance"]], parts[["sampling_covariance"]]
    )
    parts[["dependency_blocks"]] <- parts[["sampling_dependency_blocks"]]
  }
  selection <- .selection_context(
    object = context[["object"]], posterior_samples = context[["posterior_samples"]],
    newdata = context[["new_data"]]
  )
  parts[["selection_context"]] <- selection
  # Rows that are all exempt from publication bias have publication weight
  # one: no publication partition is needed, and the rows keep their Gaussian
  # covariance and dependency blocks.
  exempt <- selection[["bias_exempt"]]
  if (length(exempt) == K && all(exempt)) {
    return(parts)
  }
  groups <- .predict_joint_selection_groups(context)
  if (any(selection[["vector_rule"]] != 0L)) {
    partition <- integer(K)
    for (group in seq_along(groups)) partition[groups[[group]]] <- group
    if (any(vapply(parts[["dependency_blocks"]], function(block) {
      length(unique(partition[block])) != 1L
    }, logical(1L)))) {
      stop("Selected best-weight prediction is unavailable for integrated sources shared across publication groups.", call. = FALSE)
    }
    parts[["dependency_blocks"]] <- groups
  }
  parts
}

# ---------------------------------------------------------------------------- #
# .check_glmm_response_as_measure
# ---------------------------------------------------------------------------- #
#
# Check whether simulated GLMM counts can be converted to effect-size estimator
# draws. Raw count predictions can allow zero exposure/person-time, but the
# derived logOR/logIRR estimator cannot.
#
# ---------------------------------------------------------------------------- #
.check_glmm_response_as_measure <- function(outcome_type, outcome_data) {

  if (outcome_type == "bin" &&
      (any(outcome_data[["n1i"]] <= 0, na.rm = TRUE) ||
       any(outcome_data[["n2i"]] <= 0, na.rm = TRUE))) {
    stop(
      "GLMM response predictions with as_measure = TRUE require positive ",
      "'n1i' and 'n2i'. Use as_measure = FALSE for raw count predictions ",
      "or type = 'estimate' for latent logOR predictions.",
      call. = FALSE
    )
  }

  if (outcome_type == "pois" &&
      (any(outcome_data[["t1i"]] <= 0, na.rm = TRUE) ||
       any(outcome_data[["t2i"]] <= 0, na.rm = TRUE))) {
    stop(
      "Poisson response predictions with as_measure = TRUE require positive ",
      "'t1i' and 't2i'. Use as_measure = FALSE for raw count predictions ",
      "or type = 'estimate' for latent logIRR predictions.",
      call. = FALSE
    )
  }

  return(invisible(TRUE))
}


# ---------------------------------------------------------------------------- #
# .glmm_response_counts_to_measure
# ---------------------------------------------------------------------------- #
#
# Convert simulated GLMM response counts to escalc-style effect-size estimator
# draws. This is not the latent effect posterior; it is the sampling distribution
# of the continuity-corrected estimator applied to posterior predictive counts.
#
# ---------------------------------------------------------------------------- #
.glmm_response_counts_to_measure <- function(outcome_samples, outcome_data,
                                             outcome_type) {

  K <- nrow(outcome_data)

  if (outcome_type == "bin") {
    ai <- outcome_samples[, seq(1, 2 * K, by = 2), drop = FALSE]
    ci <- outcome_samples[, seq(2, 2 * K, by = 2), drop = FALSE]

    n1i_mat <- matrix(outcome_data[["n1i"]], nrow = nrow(ai), ncol = K, byrow = TRUE)
    n2i_mat <- matrix(outcome_data[["n2i"]], nrow = nrow(ai), ncol = K, byrow = TRUE)
    bi      <- n1i_mat - ai
    di      <- n2i_mat - ci
    zero    <- ai == 0 | bi == 0 | ci == 0 | di == 0

    ai_adj <- ai + 0.5 * zero
    bi_adj <- bi + 0.5 * zero
    ci_adj <- ci + 0.5 * zero
    di_adj <- di + 0.5 * zero

    out <- log((ai_adj * di_adj) / (bi_adj * ci_adj))

  } else if (outcome_type == "pois") {
    x1i <- outcome_samples[, seq(1, 2 * K, by = 2), drop = FALSE]
    x2i <- outcome_samples[, seq(2, 2 * K, by = 2), drop = FALSE]

    t1i_mat <- matrix(outcome_data[["t1i"]], nrow = nrow(x1i), ncol = K, byrow = TRUE)
    t2i_mat <- matrix(outcome_data[["t2i"]], nrow = nrow(x1i), ncol = K, byrow = TRUE)
    zero    <- x1i == 0 | x2i == 0

    x1i_adj <- x1i + 0.5 * zero
    x2i_adj <- x2i + 0.5 * zero

    out <- log((x1i_adj / t1i_mat) / (x2i_adj / t2i_mat))

  } else {
    stop("Unsupported GLMM response outcome type.", call. = FALSE)
  }

  colnames(out) <- paste0("yi[", seq_len(K), "]")

  return(out)
}


# ---------------------------------------------------------------------------- #
# .response_prediction_title
# ---------------------------------------------------------------------------- #
#
# Human-readable prediction title matching the response estimand.
#
# ---------------------------------------------------------------------------- #
.response_prediction_title <- function(outcome_type, as_measure) {

  if (is.element(outcome_type, c("bin", "pois"))) {
    if (as_measure) {
      return("Observed Effect-Size Estimator Posterior Prediction:")
    }
    return("Observed Counts Posterior Prediction:")
  }

  return("Observations Posterior Prediction:")
}


.condition_prediction_samples <- function(object, samples, conditional,
                                          parameters, posterior_samples = NULL,
                                          quiet = FALSE) {

  if (!conditional) {
    return(samples)
  }

  if (is.list(samples) && !is.matrix(samples)) {
    metadata <- attr(samples, "brma_mv_prediction_target", exact = TRUE)
    out <- lapply(samples, function(component_samples) {
      .condition_prediction_samples(
        object            = object,
        samples           = component_samples,
        conditional       = conditional,
        parameters        = parameters,
        posterior_samples = posterior_samples,
        quiet             = quiet
      )
    })
    if (!is.null(metadata)) {
      attr(out, "brma_mv_prediction_target") <- metadata
    }
    return(.new_brma_samples_list(out))
  }

  keep <- .conditional_parameter_rows(
    object            = object,
    parameters        = parameters,
    posterior_samples = posterior_samples,
    rule              = "OR"
  )
  sample_matrix <- as.matrix(samples)[keep, , drop = FALSE]

  if (nrow(sample_matrix) == 0L) {
    stop("No posterior samples remain after conditioning.", call. = FALSE)
  }

  if (!quiet) {
    message("Conditional posterior samples flattened to one chain.")
  }

  metadata <- attr(samples, "brma_mv_prediction_target", exact = TRUE)
  prediction_mixture <- attr(samples, "prediction_mixture", exact = TRUE)
  if (!is.null(prediction_mixture)) {
    prediction_mixture <- lapply(prediction_mixture, function(component) {
      component[keep, , drop = FALSE]
    })
  }
  out <- .new_brma_samples(
    samples            = sample_matrix,
    n_chains           = 1L,
    n_iter             = nrow(sample_matrix),
    title              = paste("Conditional", attr(samples, "title")),
    component          = .brma_samples_component(samples),
    probs              = attr(samples, "probs"),
    data               = attr(samples, "data"),
    effect_transform   = attr(samples, "effect_transform"),
    prediction_mixture = prediction_mixture
  )
  if (!is.null(metadata)) {
    attr(out, "brma_mv_prediction_target") <- metadata
  }

  return(out)
}

.conditional_effect_parameters <- function(object) {

  prior_names <- names(attr(object[["fit"]], "prior_list"))

  if ("mu" %in% prior_names) {
    return("mu")
  }
  if ("mu_intercept" %in% prior_names) {
    return("mu_intercept")
  }

  parameters <- grep("^mu_", prior_names, value = TRUE)
  if (length(parameters) > 0L) {
    return(parameters)
  }

  stop("No location parameter is available for conditional prediction.",
       call. = FALSE)
}

.conditional_heterogeneity_parameters <- function(object) {

  prior_names <- names(attr(object[["fit"]], "prior_list"))

  if ("tau" %in% prior_names) {
    return("tau")
  }
  if ("log_tau_intercept" %in% prior_names) {
    return("log_tau_intercept")
  }

  parameters <- grep("^log_tau_", prior_names, value = TRUE)
  if (length(parameters) > 0L) {
    return(parameters)
  }

  stop("No heterogeneity parameter is available for conditional prediction.",
       call. = FALSE)
}

.conditional_parameter_rows <- function(object, parameters,
                                        posterior_samples = NULL,
                                        rule = "OR") {

  BayesTools::check_char(parameters, "parameters", check_length = 0)
  BayesTools::check_char(rule, "rule", allow_values = c("AND", "OR"))

  posterior_samples <- .get_posterior_samples(object[["fit"]], posterior_samples)
  conditions <- vapply(
    parameters,
    .conditional_parameter_rows_single,
    logical(nrow(posterior_samples)),
    object            = object,
    posterior_samples = posterior_samples
  )
  conditions <- matrix(conditions, nrow = nrow(posterior_samples),
                       ncol = length(parameters))

  if (rule == "AND") {
    keep <- apply(conditions, 1, all)
  } else {
    keep <- apply(conditions, 1, any)
  }

  if (!any(keep)) {
    warning("No samples left after conditioning.", call. = FALSE,
            immediate. = TRUE)
  }

  return(keep)
}

.conditional_parameter_rows_single <- function(parameter, object,
                                               posterior_samples) {

  prior_list <- attr(object[["fit"]], "prior_list")
  random_gate_prior <- .random_allocation_inclusion_prior(
    prior_list     = prior_list,
    indicator_name = parameter
  )
  if (!is.null(random_gate_prior) && parameter %in% colnames(posterior_samples)) {
    indicator <- posterior_samples[, parameter]
    if (any(!is.finite(indicator) | !indicator %in% c(0, 1))) {
      stop(
        "Conditional random-effect inclusion indicator '", parameter,
        "' is invalid.",
        call. = FALSE
      )
    }
    return(indicator == 1)
  }
  if (!parameter %in% names(prior_list)) {
    stop("Missing prior for conditional parameter '", parameter, "'.",
         call. = FALSE)
  }

  prior <- prior_list[[parameter]]
  S     <- nrow(posterior_samples)

  if (BayesTools::is.prior.spike_and_slab(prior)) {
    indicator <- .extract_posterior_indicator(
      posterior_samples = posterior_samples,
      parameter         = parameter,
      prior             = prior
    )
    return(indicator == 1)
  }

  if (BayesTools::is.prior.mixture(prior)) {
    components <- attr(prior, "components")
    if (!all(components %in% c("null", "alternative"))) {
      stop(
        "Conditional mixture posterior distributions are available only ",
        "for 'null' and 'alternative' components.",
        call. = FALSE
      )
    }
    indicator <- .extract_posterior_indicator(
      posterior_samples = posterior_samples,
      parameter         = parameter,
      prior             = prior
    )
    return(indicator %in% which(components == "alternative"))
  }

  warning(
    "The parameter '", parameter, "' is not a conditional parameter. ",
    "All samples are assumed to come from the conditional posterior distribution.",
    call. = FALSE,
    immediate. = TRUE
  )
  return(rep(TRUE, S))
}


# ---------------------------------------------------------------------------- #
# .predict_brma_aggregate
# ---------------------------------------------------------------------------- #
#
# Aggregated prediction at the average fitted design (`newdata = TRUE`, the
# 4.0.0 interface), also the engine of pooled_effect() and
# pooled_heterogeneity(). The location is the fitted-design average of the
# fixed location and the heterogeneity is the pooled heterogeneity at the
# average fitted design, the arithmetic mean of the observation-specific tau (as
# at 4.0.0). A new true effect adds a draw from the pooled marginal
# distribution, and a new cluster effect adds a draw of the between-cluster
# component to the location. Marginal depth only; unused `dots` warn.
#
# @param type prediction type or alias; "response" needs observation-level
#   sampling variance and stops.
# @param title title of the result; NULL uses the aggregated prediction titles.
# @param heterogeneity_component component name of "terms.scale" results.
# @param prediction_interval whether the location result carries the
#   predictive mixture of one new true effect at the pooled reference (the PI
#   columns).
# ---------------------------------------------------------------------------- #
# The arguments of the aggregated prediction (predict(newdata = TRUE) and the
# pooled wrappers) that this prediction refuses or restricts. `multivariate`
# selects the wording for the brma.mv() pooled heterogeneity, which uses the
# average random design rather than fitted observations.
.check_aggregate_prediction_arguments <- function(conditioning_depth = "marginal",
                                                  V_new = NULL, as_measure = TRUE,
                                                  multivariate = FALSE) {

  BayesTools::check_bool(as_measure, "as_measure")
  if (.normalize_conditioning_depth(conditioning_depth) != "marginal") {
    if (multivariate) {
      stop(
        "Non-marginal pooled heterogeneity is not available for brma.mv() fits: ",
        "it is evaluated at the average random design and has no fitted ",
        "observation to condition on. Use conditioning_depth = \"marginal\".",
        call. = FALSE
      )
    }
    stop(
      "Non-marginal predictions require fitted observation identities and ",
      "are currently available only with newdata = NULL.",
      call. = FALSE
    )
  }
  if (!is.null(V_new)) {
    stop(
      "'V_new' is only available for known-V response or selected latent ",
      "predictions with explicit 'newdata'.",
      call. = FALSE
    )
  }

  return(invisible(TRUE))
}


.predict_brma_aggregate <- function(
    object, type, probs, bias_adjusted, output_measure, transform,
    conditional, quiet, caller, dots,
    as_measure = TRUE, V_new = NULL, conditioning_depth = "marginal",
    title = NULL, heterogeneity_component = "scale",
    prediction_interval = FALSE) {

  .warn_unused_dots(
    dots    = dots,
    allowed = ".posterior_samples",
    caller  = caller
  )

  type <- match.arg(type, c("terms", "marginal", "cluster", "estimate", "effect", "blup",
                            "response", "outcome", "terms.scale"))
  type <- switch(type,
    "marginal" = "terms",
    "effect"   = "estimate",
    "blup"     = "estimate",
    "outcome"  = "response",
    type
  )

  BayesTools::check_bool(bias_adjusted, "bias_adjusted")
  BayesTools::check_bool(conditional, "conditional")
  BayesTools::check_bool(quiet, "quiet")
  BayesTools::check_real(probs, "probs", lower = 0, upper = 1,
                         check_length = 0, allow_NULL = TRUE, allow_NA = FALSE)
  if (conditional && !.is_RoBMA(object)) {
    stop("'conditional' predictions are available only for RoBMA objects.",
         call. = FALSE)
  }
  .check_aggregate_prediction_arguments(conditioning_depth, V_new, as_measure)
  if (type == "response") {
    stop("Aggregated predictions (newdata = TRUE) are not available for type = 'response' ",
         "because observation-level sampling variance is required.", call. = FALSE)
  }
  if (type == "cluster" &&
      (inherits(object, "brma.mv") || !.is_multilevel(object))) {
    stop("type = 'cluster' is only available for multilevel (3-level) models. ",
         "Use type = 'terms' for non-multilevel models.", call. = FALSE)
  }

  data              <- object[["data"]]
  K                 <- nrow(data[["outcome"]])
  posterior_samples <- .get_posterior_samples(object[["fit"]], dots[[".posterior_samples"]])
  effect_transform  <- .effect_output_setup(
    object         = object,
    output_measure = output_measure,
    transform      = transform
  )
  if (type == "terms.scale" && .effect_output_requested(effect_transform)) {
    stop(
      "'output_measure' and 'transform' are only available for effect-size ",
      "predictions, not for type = 'terms.scale'.",
      call. = FALSE
    )
  }
  chain_info <- .brma_samples_chain_info(
    fit       = object[["fit"]],
    n_samples = nrow(posterior_samples)
  )

  ### heterogeneity at the average fitted design (mean of the observation-specific tau)
  if (type == "terms.scale") {
    if (inherits(object, "brma.mv")) {
      return(.pooled_heterogeneity_brma_mv(
        object             = object,
        probs              = probs,
        conditional        = conditional,
        component          = "all",
        .posterior_samples = posterior_samples
      ))
    }
    if (.is_scale(object) && K > 1L && !quiet) {
      message("Aggregated prediction averages tau across the scale model matrix (K = ", K, " observations).")
    }
    samples <- .pooled_heterogeneity_total_samples(object, posterior_samples)
    colnames(samples) <- "tau"
    out <- .new_brma_samples(
      samples   = samples,
      n_chains  = chain_info[["n_chains"]],
      n_iter    = chain_info[["n_iter"]],
      title     = if (is.null(title)) "Aggregated Scale Term Posterior Prediction:" else title,
      component = heterogeneity_component,
      probs     = probs,
      data      = NULL
    )
    return(.condition_prediction_samples(
      object            = object,
      samples           = out,
      conditional       = conditional,
      parameters        = .conditional_heterogeneity_parameters(object),
      posterior_samples = posterior_samples,
      quiet             = quiet
    ))
  }

  ### location at the average design, with one new effect (the PI columns
  ### use its exact predictive mixture, the other types draw it)
  if (.is_mods(object) && K > 1L && !quiet) {
    message("Aggregated prediction averages mu across the moderator model matrix (K = ", K, " observations).")
  }
  location <- .pooled_location_samples(
    object            = object,
    bias_adjusted     = bias_adjusted,
    posterior_samples = posterior_samples
  )
  new_effect <- function(center, tau) {
    matrix(
      stats::rnorm(n = nrow(location), mean = center, sd = tau),
      ncol     = 1L,
      dimnames = list(NULL, "mu")
    )
  }

  samples            <- location
  prediction_mixture <- NULL
  if (type == "terms" && prediction_interval) {
    prediction_mixture <- list(
      location = location,
      scale    = .pooled_heterogeneity_total_samples(object, posterior_samples)
    )
  } else if (type == "cluster") {
    samples <- location + new_effect(
      center = 0,
      tau    = .pooled_tau_components(object, posterior_samples)[["tau_between"]][, 1L]
    )
    colnames(samples) <- "mu_cluster"
  } else if (type == "estimate") {
    samples <- new_effect(
      center = location[, 1L],
      tau    = .pooled_heterogeneity_total_samples(object, posterior_samples)[, 1L]
    )
    colnames(samples) <- "theta"
  }

  if (is.null(title)) {
    title <- switch(
      type,
      terms    = "Aggregated Location Term Posterior Prediction:",
      cluster  = "Aggregated Cluster-Level Posterior Prediction:",
      estimate = "Aggregated True Effect Posterior Prediction:"
    )
  }
  out <- .new_effect_brma_samples(
    samples            = samples,
    n_chains           = chain_info[["n_chains"]],
    n_iter             = chain_info[["n_iter"]],
    title              = title,
    component          = if (type == "estimate") "estimate" else "location",
    probs              = probs,
    data               = NULL,
    effect_transform   = effect_transform,
    prediction_mixture = prediction_mixture
  )
  out <- .condition_prediction_samples(
    object            = object,
    samples           = out,
    conditional       = conditional,
    parameters        = .conditional_effect_parameters(object),
    posterior_samples = posterior_samples,
    quiet             = quiet
  )
  target <- list(
    method            = if (prediction_interval) "pooled_effect()" else "predict(newdata = TRUE)",
    reported_target   = "fixed-location average-expanded-design reference",
    prediction_target = "new unselected true effect at the pooled reference",
    bias_adjusted     = bias_adjusted
  )
  attr(out, "RoBMA_target") <- c(target, .selection_postfit_target_metadata(data))

  return(out)
}
