#' @name Anderson2010
#' @aliases NULL Anderson2010
#' @docType data
#' @usage Anderson2010
#' @keywords datasets
#' @title 23 experimental studies from
#' \insertCite{anderson2010violent;textual}{RoBMA} that meet the best practice criteria
#'
#' @description The data set contains correlation coefficients, sample
#' sizes, and labels for 23 experimental studies focusing on the effect of
#' violent video games on aggressive behavior.
#'
#' @format A data.frame with 3 columns and 23 observations.
#' \describe{
#'   \item{\code{r}}{Correlation coefficient.}
#'   \item{\code{n}}{Sample size.}
#'   \item{\code{name}}{Study label.}
#' }
#' @source \url{https://github.com/Joe-Hilgard/Anderson-meta}
#'
#' @references
#' \insertAllCited{}

.sanitize_frame <- function(df) {
  if (!is.data.frame(df)) return(df)
  strip_env <- function(x) {
    if (is.null(x)) return(NULL)
    if (is.environment(x) || typeof(x) == "externalptr" || is.function(x) ||
        is.language(x) || is.expression(x)) return(NULL)
    if (inherits(x, "formula") || inherits(x, "terms")) return(NULL)
    if (is.data.frame(x)) return(.sanitize_frame(x))
    at <- attributes(x)
    keep <- list()
    if (length(at)) {
      for (nm in names(at)) {
        val <- at[[nm]]
        if (nm %in% c("terms", ".Environment")) next
        if (is.environment(val) || typeof(val) == "externalptr" || is.function(val) ||
            is.language(val) || is.expression(val)) next
        if (inherits(val, "formula") || inherits(val, "terms")) next
        val <- strip_env(val)
        if (is.null(val)) next
        keep[[nm]] <- val
      }
    }
    if (is.list(x)) {
      raw <- unclass(x)
      for (i in seq_along(raw)) {
        el <- raw[[i]]
        if (is.null(el) || is.environment(el) || typeof(el) == "externalptr" || is.function(el) ||
            is.language(el) || is.expression(el) ||
            inherits(el, "formula") || inherits(el, "terms")) {
          raw[i] <- list(NULL)
        } else {
          raw[i] <- list(strip_env(el))
        }
      }
      attributes(raw) <- if (length(keep)) keep else NULL
      return(raw)
    }
    attributes(x) <- if (length(keep)) keep else NULL
    x
  }
  cols <- lapply(unclass(df), strip_env)
  out <- structure(cols, names = names(df), row.names = attr(df, "row.names", exact = TRUE),
                   class = "data.frame")
  df_attrs <- attributes(df)
  for (nm in setdiff(names(df_attrs), c("names", "row.names", "class", "terms", ".Environment"))) {
    val <- strip_env(df_attrs[[nm]])
    if (!is.null(val)) attr(out, nm) <- val
  }
  out
}

# Resolve retention once on the original rows. A numeric subset is a set
# of row indices. Missing values in unused columns must have no effect.
#' @name Bem2011
#' @aliases NULL Bem2011
#' @docType data
#' @usage Bem2011
#' @keywords datasets
#' @title 9 experimental studies from
#' \insertCite{bem2011feeling;textual}{RoBMA} as described in
#' \insertCite{bem2011must;textual}{RoBMA}
#'
#' @description The data set contains Cohen's d effect sizes, standard errors,
#' and labels for 9 experimental studies of precognition from the
#' \insertCite{bem2011feeling;textual}{RoBMA} as analyzed in his later meta-analysis
#' \insertCite{bem2011must}{RoBMA}.
#'
#' @format A data.frame with 3 columns and 9 observations.
#' \describe{
#'   \item{\code{d}}{Cohen's d effect size.}
#'   \item{\code{se}}{Standard error of d.}
#'   \item{\code{study}}{Study label.}
#' }
#' @references
#' \insertAllCited{}

.row_selection <- function(subset, n) {
  if (is.null(subset)) return(rep(TRUE, n))
  if (is.null(dim(subset)) && !anyNA(subset)) {
    if (is.logical(subset) && length(subset) == n) return(subset)
    if (is.numeric(subset) && all(is.finite(subset) & subset == floor(subset) &
                                  subset >= 1 & subset <= n)) return(seq_len(n) %in% subset)
  }
  .invalid("Supply a complete logical mask or positive row indices in 'subset'.")
}

# Normalize each predictor source independently. A table supplies raw
# variables for an additive model and is never a pre-expanded design.
#' @name Poulsen2006
#' @aliases NULL Poulsen2006
#' @docType data
#' @usage Poulsen2006
#' @keywords datasets
#' @title 5 studies with a tactile outcome assessment from
#' \insertCite{poulsen2006potassium;textual}{RoBMA} of the effect of potassium-containing toothpaste
#' on dentine hypersensitivity
#'
#' @description The data set contains Cohen's d effect sizes, standard errors,
#' and labels for 5 studies assessing the tactile outcome from a meta-analysis of
#' the effect of potassium-containing toothpaste on dentine hypersensitivity
#' \insertCite{poulsen2006potassium}{RoBMA} which was used as an example in
#' \insertCite{bartos2021bayesian;textual}{RoBMA}.
#'
#' @format A data.frame with 3 columns and 5 observations.
#' \describe{
#'   \item{\code{d}}{Cohen's d effect size.}
#'   \item{\code{se}}{Standard error of d.}
#'   \item{\code{study}}{Study label.}
#' }
#' @references
#' \insertAllCited{}

.predictor_input <- function(value, key, n, parsing) {
  if (inherits(value, "formula")) {
    .check_formula_source(value, key, parsing)
    if (length(value) == 3L) {
      warning(warningCondition(sprintf("The left-hand side of '%s' was ignored. Use a one-sided formula.", key),
                               class = "RoBMA_predictor_response_ignored", call = NULL))
      value <- stats::as.formula(call("~", value[[3L]]), env = environment(value))
    }
    return(list(formula = value))
  }
  if (!is.matrix(value) && !is.data.frame(value)) {
    .invalid(sprintf("Supply a formula, matrix or data frame for '%s'.", key))
  }
  if (nrow(value) != n) {
    .invalid(sprintf("The number of rows in '%s' must equal the number of input observations.", key))
  }
  if (is.matrix(value)) value <- as.data.frame(value, optional = FALSE)
  ids <- names(value)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids) || "." %in% ids) {
    .invalid(sprintf("Use distinct, nonempty predictor names in '%s' and avoid '.'.", key))
  }
  if (!all(vapply(value, function(x) is.atomic(x) && is.null(dim(x)), logical(1)))) {
    .invalid(sprintf("Use one vector per predictor column in '%s'.", key))
  }
  # Construct symbols directly. An operator in a column name must not
  # implicitly create a transformation or interaction.
  rhs <- if (length(ids)) Reduce(function(left, right) call("+", left, right),
                                 lapply(ids, as.name)) else 1
  list(formula = stats::as.formula(call("~", rhs), env = baseenv()), table = value)
}

#' @name Kroupova2021
#' @aliases NULL Kroupova2021
#' @docType data
#' @usage Kroupova2021
#' @keywords datasets
#' @title 881 estimates from 69 studies of a relationship between employment and
#' educational outcomes collected by \insertCite{kroupova2024student;textual}{RoBMA}
#'
#' @description The data set contains partial correlation coefficients, standard errors,
#' study labels, sample sizes, type of the educational outcome, intensity of the
#' employment, gender of the student population, study location, study design, whether
#' the study controlled for endogeneity, and whether the study controlled for motivation.
#' The original data set including additional variables and the publication are
#' available from the project page.
#' (Note that some correlations, standard errors and employment intensities are missing.)
#'
#' @format A data.frame with 11 columns and 881 observations.
#' \describe{
#'   \item{\code{r}}{Partial correlation coefficient.}
#'   \item{\code{se}}{Standard error of r.}
#'   \item{\code{study}}{Study label.}
#'   \item{\code{sample_size}}{Sample size.}
#'   \item{\code{education_outcome}}{Type of educational outcome.}
#'   \item{\code{employment_intensity}}{Employment intensity.}
#'   \item{\code{students_gender}}{Gender composition of the student sample.}
#'   \item{\code{location}}{Study location.}
#'   \item{\code{design}}{Study design.}
#'   \item{\code{endogenity_control}}{Whether endogeneity was controlled.}
#'   \item{\code{motivation_control}}{Whether motivation was controlled.}
#' }
#' @source \url{https://meta-analysis.cz/students/}
#'
#' @references
#' \insertAllCited{}

.predictor_inputs <- function(mods, scale, n, mv, parsing) {
  location <- .predictor_input(if (is.null(mods)) ~1 else mods, "mods", n, parsing)
  separate <- is.list(scale) && !is.null(scale) && !is.data.frame(scale) && !inherits(scale, "formula")
  if (separate) {
    if (!mv) .invalid("Named component scales require a random formula.")
    if (!length(scale) || is.null(names(scale)) || anyNA(names(scale)) ||
        any(!nzchar(names(scale))) || anyDuplicated(names(scale))) {
      .invalid("Supply distinct, nonempty names for the scale components.")
    }
    scales <- setNames(lapply(names(scale), function(key) {
      .predictor_input(scale[[key]], paste0("scale$", key), n, parsing)
    }), names(scale))
  } else scales <- if (is.null(scale)) list() else list(.predictor_input(scale, "scale", n, parsing))
  list(location = location, scales = scales, separate = separate)
}

#' @name Lui2015
#' @aliases NULL Lui2015
#' @docType data
#' @usage Lui2015
#' @keywords datasets
#' @title 18 studies of a relationship between acculturation mismatch and
#' intergenerational cultural conflict collected by
#' \insertCite{lui2015intergenerational;textual}{RoBMA}
#'
#' @description The data set contains correlation coefficients r,
#' sample sizes n, and labels for each study assessing the
#' relationship between acculturation mismatch (that is the result of the contrast
#' between the collectivist cultures of Asian and Latin immigrant groups
#' and the individualist culture in the United States) and intergenerational cultural
#' conflict \insertCite{lui2015intergenerational}{RoBMA} which was used as an
#' example in \insertCite{bartos2020adjusting;textual}{RoBMA}.
#'
#' @format A data.frame with 3 columns and 18 observations.
#' \describe{
#'   \item{\code{r}}{Correlation coefficient.}
#'   \item{\code{n}}{Sample size.}
#'   \item{\code{study}}{Study label.}
#' }
#' @references
#' \insertAllCited{}

.same_predictor <- function(x, y) {
  if (is.numeric(x) && is.numeric(y)) return(identical(as.numeric(x), as.numeric(y)))
  identical(unname(x), unname(y))
}

#' @name Andrews2021
#' @aliases NULL Andrews2021
#' @docType data
#' @usage Andrews2021
#' @keywords datasets
#' @title 39 study rows on household chaos and child executive functions
#' from a meta-analysis by
#' \insertCite{andrews2021examining;textual}{RoBMA}
#'
#' @description The data set contains raw correlation coefficients and
#' sampling information using \pkg{metafor}-compatible column names
#' (\code{ri}, \code{vi}, \code{sei}, \code{ni}, and \code{slab}), together with
#' study-level moderators from the original data set. Three source rows have
#' missing effect-size inputs. The original data set assessed the
#' effect of household chaos on child executive functions
#' \insertCite{andrews2021examining}{RoBMA} and was used as an example in
#' \insertCite{bartos2023robust;textual}{RoBMA}.
#'
#' @format A data.frame with 15 columns and 39 observations.
#' \describe{
#'   \item{\code{study_id}}{Source row identifier.}
#'   \item{\code{slab}}{Study label.}
#'   \item{\code{ri}}{Raw correlation coefficient.}
#'   \item{\code{vi}}{Sampling variance of the raw correlation coefficient.}
#'   \item{\code{sei}}{Sampling standard error of the raw correlation coefficient.}
#'   \item{\code{ni}}{Sample size.}
#'   \item{\code{year}}{Publication year.}
#'   \item{\code{percent_female}}{Percentage of female children in the sample.}
#'   \item{\code{age}}{Mean age of the children in years.}
#'   \item{\code{assessment_interval_months}}{Time between household-chaos and executive-function assessments in months.}
#'   \item{\code{dissertation}}{Whether the study was a dissertation.}
#'   \item{\code{percent_minority}}{Percentage of minority participants in the sample.}
#'   \item{\code{percent_low_parental_education}}{Percentage of parents with high school, GED, or lower education.}
#'   \item{\code{hc_dimension}}{Household-chaos dimension using the source coding.}
#'   \item{\code{measure}}{Executive-function assessment type, direct or informant.}
#' }
#' @references
#' \insertAllCited{}

.training_frame <- function(data, n, use, missing, predictors, random, env) {
  if (!ncol(data)) data <- data.frame(row.names = seq_len(n))
  if (nrow(data) != n) .invalid("The data and response lengths differ.")
  formulas <- function(x) if (inherits(x, "formula")) list(x) else x
  random <- formulas(random)
  fixed <- c(list(predictors$location), predictors$scales)
  variables <- required <- character()
  for (input in fixed) {
    ids <- all.vars(input$formula)
    variables <- union(variables, ids)
    if (is.null(input$table)) {
      required <- union(required, ids)
    } else {
      for (x in input$table) missing <- missing | is.na(x)
    }
  }
  random_names <- character()
  indices <- character()
  if (!is.null(random) && !is.list(random)) .invalid("Supply random formulas.")
  for (f in random) {
    parsed <- .random_syntax(f)
    if (parsed$kind %in% c("ar", "cs", "hcs", "har") && is.name(parsed$expr)) {
      indices <- union(indices, as.character(parsed$expr))
    }
    random_names <- union(random_names, all.vars(f))
  }
  required <- union(required, random_names)
  for (nm in setdiff(required, names(data))) {
    value <- get0(nm, envir = env, inherits = TRUE)
    if (is.null(value) || length(value) != n || !is.null(dim(value)) || !is.atomic(value)) {
      .invalid(paste("Unknown moderator or grouping variable", nm))
    }
    data[[nm]] <- value
  }
  for (nm in required) {
    x <- data[[nm]]
    if (!is.atomic(x) || !is.null(dim(x))) .invalid(paste("Use a single vector for", nm))
    missing <- missing | is.na(x)
  }
  omitted <- which(use & missing)
  dropped <- length(omitted)
  use <- use & !missing
  if (!any(use)) .invalid("No observations remain after subsetting and missing-value removal.")
  result <- .sanitize_frame(droplevels(data[use, , drop = FALSE]))
  for (nm in indices) {
    x <- data[[nm]]
    if (!is.factor(x)) next
    lost <- setdiff(as.character(x[!is.na(x)]), as.character(x[use]))
    if (length(lost) && nm %in% variables) {
      stop(errorCondition(sprintf(paste0("Row selection removes level(s) %s of '%s', used both as a ",
        "structured index and a predictor. Use separate columns to keep the original index distances."),
        paste(lost, collapse = ", "), nm), class = c("RoBMA_structured_index_level_removed",
        "RoBMA_data_error", "RoBMA_input_error", "RoBMA_error"), call = NULL))
    }
    result[[nm]] <- x[use]
  }
  if (dropped) warning(warningCondition(
    sprintf("%d observation(s) removed due to missing values.", dropped),
    class = "RoBMA_missing_rows", rows = omitted, call = NULL))
  # Every design sees the same retained observations but draws named
  # variables from its own source. In particular a table in mods cannot
  # overwrite a scale variable of the same name, or vice versa.
  retained <- function(input) {
    if (is.null(input$table)) return(result)
    .sanitize_frame(droplevels(input$table[use, , drop = FALSE]))
  }
  location <- retained(predictors$location)
  for (id in intersect(random_names, names(predictors$location$table))) {
    if (!.same_predictor(location[[id]], result[[id]])) {
      .invalid(sprintf("'%s' has different values in 'mods' and 'random'. Use distinct names.", id))
    }
  }
  scales <- lapply(predictors$scales, retained)
  # A regression grid uses one column per name. Detect incompatible
  # axes here while the retained role-specific covariates are available.
  plot_data <- NULL
  if (any(vapply(fixed, function(input) !is.null(input$table), logical(1)))) {
    frames <- c(list(location), scales)
    values <- list()
    conflicts <- character()
    for (i in seq_along(fixed)) {
      for (id in all.vars(fixed[[i]]$formula)) {
        x <- frames[[i]][[id]]
        if (is.null(values[[id]])) values[[id]] <- x
        else if (!.same_predictor(values[[id]], x)) conflicts <- union(conflicts, id)
      }
    }
    plot_data <- list(values = values, conflicts = conflicts)
  }
  list(data = result, use = use, location = location, scales = scales, plot_data = plot_data)
}

# A flat inspection table cannot show two different columns under one
# name. Keep the aligned inputs by role when the flat view loses values.
#' @name Wang2025
#' @aliases NULL Wang2025
#' @docType data
#' @usage Wang2025
#' @keywords datasets
#' @title 70 effect sizes from a meta-analysis of ChatGPT's impact on student learning
#' by \insertCite{wang2025effect;textual}{RoBMA}
#'
#' @description The data set contains Hedges' g effect sizes, standard errors,
#' sample sizes for experimental and control groups, and various study characteristics
#' including grade level, type of course, duration, learning model, role of ChatGPT,
#' and area of ChatGPT application. The meta-analysis examined the effect of ChatGPT
#' on students' learning performance, learning perception, and higher-order thinking
#' \insertCite{wang2025effect}{RoBMA}.
#'
#' @format A data.frame with 12 columns and 70 observations.
#' \describe{
#'   \item{\code{Learning_effect}}{Learning-effect outcome category.}
#'   \item{\code{Author_year}}{Author-year study label.}
#'   \item{\code{N_EG}}{Experimental-group sample size.}
#'   \item{\code{N_CG}}{Control-group sample size.}
#'   \item{\code{g}}{Hedges' g effect size.}
#'   \item{\code{Grade_level}}{Grade level.}
#'   \item{\code{Type_of_course}}{Course type.}
#'   \item{\code{Duration}}{Study duration.}
#'   \item{\code{Learning_model}}{Learning model.}
#'   \item{\code{Role_of_ChatGPT}}{Role of ChatGPT in the intervention.}
#'   \item{\code{Area_of_ChatGPT_application}}{Application area.}
#'   \item{\code{se}}{Standard error of g.}
#' }
#' @references
#' \insertAllCited{}

.inspect_predictors <- function(data, frame, predictors) {
  plotted <- frame$plot_data
  if (is.null(plotted)) return(data)
  replaced <- Filter(function(id) !.same_predictor(data[[id]], plotted$values[[id]]),
                     names(plotted$values))
  conflicts <- union(plotted$conflicts, replaced)
  if (!length(conflicts)) return(data)
  select <- function(input, rows) rows[intersect(conflicts, all.vars(input$formula))]
  attr(data, "predictor_inputs") <- list(
    mods = select(predictors$location, frame$location),
    scale = Map(select, predictors$scales, frame$scales))
  warning(warningCondition(paste0("Distinct inputs share the name(s) ", paste(conflicts, collapse = ", "),
    ". Inspect attr(result, 'predictor_inputs') for the retained moderator and scale values."),
    class = "RoBMA_predictor_name_conflict", call = NULL))
  data
}

# The covariance matrix with the matrices of a list on its diagonal, as in metafor.
.block_diagonal <- function(V) {
  square <- vapply(V, function(x) is.matrix(x) && is.numeric(x) && nrow(x) == ncol(x) && nrow(x) > 0L, NA)
  if (!all(square)) .invalid("A list 'V' needs numeric square matrices.")
  size <- vapply(V, nrow, 0L)
  start <- cumsum(size) - size
  result <- matrix(0, sum(size), sum(size))
  for (j in seq_along(V)) {
    rows <- start[j] + seq_len(size[j])
    result[rows, rows] <- V[[j]]
  }
  result
}

#' @name ManyLabs16
#' @aliases NULL ManyLabs16
#' @docType data
#' @usage ManyLabs16
#' @keywords datasets
#' @title 55 effect sizes from Many Labs 2 replication studies of
#' \insertCite{tversky1981framing;textual}{RoBMA} framing effects
#'
#' @description The data set contains standardized mean differences (y) and standard errors (se)
#' from 55 replication studies of the framing effect originally described by
#' \insertCite{tversky1981framing;textual}{RoBMA}. These studies were part of the
#' Many Labs 2 project examining variation in replicability across samples and settings
#' \insertCite{klein2018many;textual}{RoBMA}.
#'
#' @format A data.frame with 2 columns and 55 observations.
#' \describe{
#'   \item{\code{y}}{Standardized mean difference.}
#'   \item{\code{se}}{Standard error of y.}
#' }
#' @references
#' \insertAllCited{}
.gaussian_inputs <- function(column, n) {
  V <- column("V")
  vi <- column("vi")
  se <- column("sei")
  if (is.null(V) == (is.null(vi) && is.null(se))) .invalid("Supply either 'V' or 'vi'/'sei'.")
  factor <- if (inherits(V, "known_v_factor")) V
  if (!is.null(factor)) V <- diag(factor$diagonal, nrow = length(factor$diagonal)) + tcrossprod(factor$loading)
  if (is.list(V) && !is.data.frame(V) && length(V)) V <- .block_diagonal(V)
  if (is.matrix(V)) {
    if (!is.numeric(V) || !identical(dim(V),c(n,n))) .invalid("Supply a square V aligned with yi.")
    vi <- diag(V)
  } else if (!is.null(V)) {
    vi <- V
    V <- NULL
  }
  for (x in list(vi,se)) {
    if (!is.null(x) && (!is.numeric(x) || length(x) != n || !is.null(dim(x)))) {
      .invalid("Supply one numeric sampling uncertainty per observation.")
    }
  }
  missing <- if (is.null(vi)) is.na(se) else if (is.null(se)) is.na(vi) else is.na(vi) & is.na(se)
  list(V=V, vi=vi, se=se, factor=factor, missing=missing)
}

#' @name Hoppen2025
#' @aliases NULL Hoppen2025
#' @docType data
#' @usage Hoppen2025
#' @keywords datasets
#' @title 37 studies from a meta-analysis of social comparison as a behavior change technique
#' by \insertCite{hoppen2025meta;textual}{RoBMA}
#'
#' @description The data set contains Cohen's d effect sizes, variances, and study
#' characteristics including outcome type, feedback level, social comparison type,
#' number of sessions, sample type, sample size, and country. The meta-analysis
#' examined social comparison as a behavior change technique across the behavioral
#' sciences \insertCite{hoppen2025meta}{RoBMA}.
#'
#' @format A data.frame with 9 columns and 37 observations.
#' \describe{
#'   \item{\code{d}}{Cohen's d effect size.}
#'   \item{\code{v}}{Sampling variance of d.}
#'   \item{\code{outcome}}{Outcome type.}
#'   \item{\code{feedback_level}}{Feedback level.}
#'   \item{\code{social_comparison_type}}{Social-comparison type.}
#'   \item{\code{sessions}}{Number of sessions.}
#'   \item{\code{sample_type}}{Sample type.}
#'   \item{\code{sample_size}}{Sample size.}
#'   \item{\code{country}}{Country.}
#' }
#' @references
#' \insertAllCited{}

.gaussian_domain <- function(x, id, measure, rows = seq_along(x), allow_zero = FALSE) {
  maximum <- if (measure=="GEN") 1e9 else 1000
  lo <- switch(id,yi=-maximum,sei=1e-6,1e-12)
  hi <- if (id %in% c("yi","sei")) maximum else maximum^2
  if (is.null(x)) return(invisible(NULL))
  bad <- which(!is.na(x) & (!is.finite(x) | (x < lo & (!allow_zero | x != 0)) | x > hi))
  if (length(bad)) {
    i <- bad[1L]
    remedy <- if (measure=="GEN") "Rescale effects, uncertainties and priors consistently." else
      "Check the effect measure, its analysis scale and sampling uncertainty."
    stop(errorCondition(sprintf("Input row %d has '%s' = %.17g outside the supported range [%g, %g] for measure '%s'. %s",
      rows[i],id,x[i],lo,hi,measure,remedy),
      class=c("RoBMA_data_outside_numerical_domain","RoBMA_data_error","RoBMA_input_error","RoBMA_error"),
      row=rows[i], quantity=id, value=x[i], lower=lo, upper=hi, measure=measure, call=NULL))
  }
  invisible(NULL)
}

#' @name Weingarten2018
#' @aliases NULL Weingarten2018
#' @docType data
#' @usage Weingarten2018
#' @keywords datasets
#' @title 582 effect sizes examining the ease-of-retrieval effect
#' from a meta-analysis by \insertCite{weingarten2018does;textual}{RoBMA}
#'
#' @description The data set contains correlation coefficients between the manipulation
#' and outcome variable (r_xy), sample sizes (N), and various study characteristics
#' including publication status, country (USA vs. other), number of few and many
#' examples requested, whether the trial targeted episodic memory, paradigm type (standard vs. other),
#' dataset type (proximal vs. distal), and mediation variables (r_xm, r_my).
#' The meta-analysis examined whether subjective ease mediates the ease-of-retrieval effect,
#' where participants list either few or many examples and then make judgments
#' \insertCite{weingarten2018does}{RoBMA}.
#'
#' @format A data.frame with 12 columns and 582 observations.
#' \describe{
#'   \item{\code{r_xy}}{Correlation between manipulation and outcome.}
#'   \item{\code{N}}{Sample size.}
#'   \item{\code{paper_id}}{Paper identifier.}
#'   \item{\code{published}}{Publication-status indicator.}
#'   \item{\code{USA}}{Whether the study was conducted in the USA.}
#'   \item{\code{number_of_few}}{Number of examples in the few-examples condition.}
#'   \item{\code{number_of_many}}{Number of examples in the many-examples condition.}
#'   \item{\code{episodic_memory}}{Whether the trial targeted episodic memory.}
#'   \item{\code{standard_paradigm}}{Whether the standard paradigm was used.}
#'   \item{\code{proximal_dataset}}{Whether the data set was proximal.}
#'   \item{\code{r_xm}}{Correlation between manipulation and mediator.}
#'   \item{\code{r_my}}{Correlation between mediator and outcome.}
#' }
#' @references
#' \insertAllCited{}

.retained_gaussian_rows <- function(y, sampling, use, measure, mv) {
  rows <- which(use)
  y <- as.numeric(y[use])
  vi <- sampling$vi[use]
  se <- sampling$se[use]
  .gaussian_domain(y,"yi",measure,rows)
  .gaussian_domain(se,"sei",measure,rows)
  .gaussian_domain(vi,if (is.null(sampling$V)) "vi" else "diag(V)",measure,rows)
  se <- .gaussian_se(vi,se)
  V <- if (mv) {
    if (is.null(sampling$V)) diag(se^2, length(y)) else
      matrix(as.numeric(sampling$V[use,use,drop=FALSE]), length(y), length(y))
  }
  list(y=y, se=as.numeric(se), V=V, family="normal", factor=sampling$factor)
}

#' @name Johnides2025
#' @aliases NULL Johnides2025
#' @docType data
#' @usage Johnides2025
#' @keywords datasets
#' @title 412 effect sizes from a meta-analysis of secondary benefits of family-based treatments
#' by \insertCite{johnides2025secondary;textual}{RoBMA}
#'
#' @description The data set contains Cohen's d effect sizes, standard errors, and study labels
#' from a meta-analysis investigating the extent to which family-based treatments for children
#' with mental health, physical health, and developmental disorders provide secondary benefits
#' to the children's siblings and caregivers \insertCite{johnides2025secondary}{RoBMA}.
#'
#' @format A data.frame with 3 columns and 412 observations.
#' \describe{
#'   \item{\code{study}}{Study label.}
#'   \item{\code{d}}{Cohen's d effect size.}
#'   \item{\code{se}}{Standard error of d.}
#' }
#' @references
#' \insertAllCited{}

.count_inputs <- function(column, n, measure) {
  keys <- if (measure=="OR") c("ai","bi","ci","di","n1i","n2i") else c("x1i","x2i","t1i","t2i")
  values <- setNames(lapply(keys, column), keys)
  missing <- rep(FALSE,n)
  for (key in keys) {
    x <- values[[key]]
    if (is.null(x)) next
    if (!is.numeric(x) || !is.null(dim(x)) || length(x)!=n) .invalid(paste("Invalid arm data for",key))
    if (!key %in% c("t1i","t2i") &&
        any(!is.na(x) & (!is.finite(x) | x < 0 | x != floor(x) | x > .Machine$integer.max))) {
      .invalid(paste("Use nonnegative integer counts for",key))
    }
    missing <- missing | is.na(x)
  }
  list(values=values, missing=missing)
}

#' @name Havrankova2025
#' @aliases NULL Havrankova2025
#' @docType data
#' @usage Havrankova2025
#' @keywords datasets
#' @title 1159 effect sizes from a meta-analysis of beauty and professional success
#' by \insertCite{havrankova2025beauty;textual}{RoBMA}
#'
#' @description The data set contains effect sizes (percent increase in earnings), standard errors,
#' study identifiers, sample sizes, and the type of customer contact (no, some, or direct).
#' The meta-analysis examined the relationship between perceived beauty and professional success
#' \insertCite{havrankova2025beauty}{RoBMA}.
#'
#' @format A data.frame with 5 columns and 1159 observations.
#' \describe{
#'   \item{\code{y}}{Effect size: percent increase in earnings.}
#'   \item{\code{se}}{Standard error of y.}
#'   \item{\code{facing_customer}}{Type of customer contact.}
#'   \item{\code{study_id}}{Study identifier.}
#'   \item{\code{N}}{Sample size.}
#' }
#' @references
#' \insertAllCited{}

.gaussian_se <- function(vi,se) {
  if (is.null(se)) se <- sqrt(vi)
  if (!is.null(vi)) {
    both <- !is.na(se) & !is.na(vi)
    if (any(abs(se[both]-sqrt(vi[both])) > .Machine$double.eps * pmax(se[both],sqrt(vi[both])))) {
      .invalid("The provided 'vi' and 'sei' values are inconsistent.")
    }
    se[!is.na(vi)] <- sqrt(vi[!is.na(vi)])
  }
  se
}
