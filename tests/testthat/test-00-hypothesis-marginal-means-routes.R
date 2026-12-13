.marginal_means_route_test_parameter <- function(a, b, condition_keys = NULL,
                                                 parameter = "mu_alloc") {

  # Each level is one N(0, 1) coefficient of the joint prior context.
  levels <- list(
    A = with_draw_metadata(
      a,
      class          = c("marginal_posterior.simple", "numeric"),
      linear_weights = c(a = 1, b = 0),
      prior_density  = BayesTools::prior("normal", list(mean = 0, sd = 1)),
      atoms          = BayesTools::posterior_atom_attribute()
    ),
    B = with_draw_metadata(
      b,
      class          = c("marginal_posterior.simple", "numeric"),
      linear_weights = c(a = 0, b = 1),
      prior_density  = BayesTools::prior("normal", list(mean = 0, sd = 1)),
      atoms          = BayesTools::posterior_atom_attribute()
    )
  )
  if (!is.null(condition_keys)) {
    BayesTools::posterior_metadata(levels[["A"]], "condition") <-
      list(condition_key = condition_keys[[1L]])
    BayesTools::posterior_metadata(levels[["B"]], "condition") <-
      list(condition_key = condition_keys[[2L]])
  }
  class(levels) <- c(
    "marginal_posterior.factor",
    "marginal_posterior",
    "list"
  )
  attr(levels, "parameter") <- parameter
  BayesTools::posterior_metadata(levels, "prior_context") <-
    BayesTools:::.prior_density_context(
      prior_list = list(
        a = BayesTools::prior("normal", list(mean = 0, sd = 1)),
        b = BayesTools::prior("normal", list(mean = 0, sd = 1))
      ),
      column_names = c("a", "b"),
      n_grid       = 128
    )

  return(levels)
}


.marginal_means_route_test_object <- function(model_averaged = TRUE, two = FALSE) {

  averaged <- .marginal_means_route_test_parameter(
    a = c(rep(1, 75), rep(-1, 25)),
    b = rep(0, 100)
  )
  conditional <- .marginal_means_route_test_parameter(
    a              = rep(1, 100),
    b              = rep(0, 100),
    condition_keys = c("event-A", "event-B")
  )
  inference <- structure(
    list(
      averaged    = list(mu_alloc = averaged),
      conditional = list(mu_alloc = conditional),
      inference   = list()
    ),
    class = c("marginal_inference", "list")
  )
  # This fixture intentionally has only stored marginal draws. There is no
  # fitted model from which to rebuild a combination under another event.
  source_class <- if (model_averaged) c("RoBMA", "brma") else "brma"
  object <- list(
    inference      = inference,
    term_map       = data.frame(
      term             = "alloc",
      parameter        = "mu_alloc",
      label            = "alloc",
      stringsAsFactors = FALSE
    ),
    density_method = "KDE",
    model_averaged = model_averaged
  )
  class(object) <- "marginal_means.brma"
  if (two) object <- .marginal_means_route_add_parameter(object)
  .test_marginal_analysis(object, classes = source_class, fitted = FALSE)
}


.marginal_means_route_two_parameter_object <- function(model_averaged = TRUE) {
  .marginal_means_route_test_object(model_averaged, two = TRUE)
}


# A second parameter has the same levels but 40% of the averaged draws of
# level A above zero, compared to 75% for alloc.
.marginal_means_route_add_parameter <- function(object) {

  object[["inference"]][["averaged"]][["mu_other"]] <-
    .marginal_means_route_test_parameter(
      a         = c(rep(1, 40), rep(-1, 60)),
      b         = rep(0, 100),
      parameter = "mu_other"
    )
  object[["inference"]][["conditional"]][["mu_other"]] <-
    .marginal_means_route_test_parameter(
      a              = rep(1, 100),
      b              = rep(0, 100),
      condition_keys = c("event-A", "event-B"),
      parameter      = "mu_other"
    )
  object[["term_map"]] <- rbind(
    object[["term_map"]],
    data.frame(
      term             = "other",
      parameter        = "mu_other",
      label            = "other",
      stringsAsFactors = FALSE
    )
  )

  return(object)
}


test_that("cross-level region hypotheses use direct averaged odds", {

  object <- .marginal_means_route_test_object(model_averaged = TRUE)
  out <- hypothesis(
    object,
    "alloc[A] > alloc[B]",
    conditional = FALSE,
    include_probabilities = TRUE, include_method = TRUE,
    seed    = 913
  )

  posterior_odds <- (75 / 100) / (25 / 100)
  prior_odds     <- 0.5 / 0.5
  direct_bf      <- posterior_odds / prior_odds

  expect_equal(out[["posterior_prob_alt"]], 0.75, tolerance = 1e-12)
  expect_equal(out[["prior_prob_alt"]], 0.5, tolerance = 0.01)
  expect_equal(as.numeric(attr(out, "raw_BF")), direct_bf, tolerance = 0.12)
  expect_equal(out[["method"]], "prior-posterior odds")
})


test_that("cross-level region counts ignore density sample budgets", {

  object <- .marginal_means_route_test_object(model_averaged = TRUE)
  hypothesis_text <- "alloc[A] > alloc[B]"

  kde <- hypothesis(
    object,
    hypothesis_text,
    conditional = FALSE,
    include_probabilities = TRUE,
    seed    = 913
  )
  iwmde <- hypothesis(
    object,
    hypothesis_text,
    conditional = FALSE,
    density_method  = "IWMDE",
    density_control = list(samples = 20),
    include_probabilities = TRUE,
    seed            = 913
  )
  qcmde <- hypothesis(
    object,
    hypothesis_text,
    conditional = FALSE,
    density_method  = "qCMDE",
    density_control = list(samples = 20),
    include_probabilities = TRUE,
    seed            = 913
  )

  expect_identical(iwmde, kde)
  expect_identical(qcmde, kde)
  expect_equal(kde[["posterior_prob_alt"]], 0.75, tolerance = 1e-12)
})


test_that("model-averaged marginal-means statements use one posterior per statement", {

  object <- .marginal_means_route_test_object(model_averaged = TRUE)
  single <- .marginal_means_route_test_object(model_averaged = FALSE)

  # A statement uses the conditional marginal means by default and the
  # averaged ones on request, whatever it states: a point, a region, or both.
  for (statement in c("alloc[A] = 0", "alloc[A] > 0", "alloc[A] = 0 vs alloc[A] > 0")) {
    plan <- engine_plan_marginal_means(object, statement)
    expect_identical(plan[["inference_type"]], "conditional", info = statement)
    expect_null(plan[["refusal"]], info = statement)
    averaged <- engine_plan_marginal_means(object, statement, conditional = FALSE)
    expect_identical(averaged[["inference_type"]], "averaged", info = statement)
    # a single model has one posterior
    expect_identical(
      engine_plan_marginal_means(single, statement)[["inference_type"]], "averaged",
      info = statement
    )
  }

  # The levels of this object are conditioned on different events, and it
  # holds no fitted model to condition a combination of them on its own
  # event: a statement that combines the levels is a statement to restate.
  error <- tryCatch(hypothesis(object, "alloc[A] = 0 vs alloc[B] != 0"), error = identity)
  expect_identical(
    class(error),
    c("BayesTools_hypothesis_statement", "error", "condition")
  )
  expect_match(conditionMessage(error), "are conditioned on different events")
  expect_error(hypothesis(object, "alloc[A] = alloc[B]"), "different")
  # On the averaged marginal means the levels share one posterior.
  expect_s3_class(
    hypothesis(object, "alloc[A] > alloc[B]", conditional = FALSE, seed = 913),
    "BayesTools_hypothesis_BF"
  )

  # A nonlinear expression of the levels is a statement to restate.
  error <- tryCatch(hypothesis(single, "alloc[A] * alloc[B] = 0"), error = identity)
  expect_identical(
    class(error),
    c("BayesTools_hypothesis_statement", "error", "condition")
  )
  expect_error(
    hypothesis(single, "alloc[A] * alloc[B] = 0"),
    "A linear target must be a linear combination of levels of 'mu_alloc' and numbers.",
    fixed = TRUE
  )
})


test_that("single-model point hypotheses use averaged marginal draws", {

  object <- .marginal_means_route_test_object(model_averaged = FALSE)
  captured <- NULL
  # The engine evaluates a group with the draw-based method directly.
  testthat::local_mocked_bindings(
    .hypothesis_BF_draws = function(posterior, ...) {

      captured <<- posterior[["conditional"]]
      return("ok")
    },
    .package = "BayesTools"
  )

  expect_equal(hypothesis(object, "alloc[A] = 0"), "ok")
  expect_identical(captured, object[["inference"]][["averaged"]])
})


test_that("single-model marginal hypotheses share one averaged posterior", {

  object <- .marginal_means_route_test_object(model_averaged = FALSE)
  plans <- function(statements) {
    lapply(statements, function(statement) {
      engine_plan_marginal_means(object, statement, parameter = "mu_alloc")
    })
  }

  mixed             <- plans("mu_alloc[A] > 0 vs mu_alloc[A] = 0")
  cross_level_point <- plans("mu_alloc[A] - mu_alloc[B] = 0")
  mixed_statements  <- plans(c("mu_alloc[A] = 0", "mu_alloc[A] > 0"))

  for (request in list(mixed, cross_level_point, mixed_statements)) {
    for (plan in request) {
      expect_identical(plan[["inference_type"]], "averaged")
      expect_null(plan[["refusal"]])
    }
  }
})


test_that("cross-level point densities ignore child-level ordinates", {

  object <- .marginal_means_route_test_object(model_averaged = FALSE)
  hypothesis_text <- "alloc[A] - alloc[B] = 0"
  baseline <- suppressWarnings(hypothesis(
    object,
    hypothesis_text,
    conditional = FALSE,
    include_densities = TRUE, include_method = TRUE,
    seed    = 819
  ))

  levels <- object[["inference"]][["averaged"]][["mu_alloc"]]
  BayesTools::posterior_metadata(levels[["A"]], "posterior_ordinate") <-
    BayesTools::posterior_ordinate_attribute(
      value = 0, ordinate = 1e-12, method = "bogus-child-A",
      density_method = "qCMDE"
    )
  BayesTools::posterior_metadata(levels[["B"]], "posterior_ordinate") <-
    BayesTools::posterior_ordinate_attribute(
      value = 0, ordinate = 1e12, method = "bogus-child-B",
      density_method = "qCMDE"
    )
  object[["inference"]][["averaged"]][["mu_alloc"]] <- levels
  perturbed <- suppressWarnings(hypothesis(
    object,
    hypothesis_text,
    conditional = FALSE,
    include_densities = TRUE, include_method = TRUE,
    seed    = 819
  ))

  expect_identical(perturbed, baseline)
  expect_identical(baseline[["method"]], "Savage-Dickey (KDE)")
})


test_that("marginal-means plans are rebuilt for each public request", {

  object   <- .marginal_means_route_test_object(model_averaged = FALSE)
  original <- BayesTools:::.hypothesis_model_plan_marginal_means_build
  builds   <- 0L
  testthat::local_mocked_bindings(
    .hypothesis_model_plan_marginal_means_build = function(...) {
      builds <<- builds + 1L
      original(...)
    },
    .package = "BayesTools"
  )

  first  <- hypothesis(object, "alloc[A] > alloc[B]", include_probabilities = TRUE, seed = 913)
  expect_identical(builds, 1L)
  again  <- hypothesis(object, "alloc[A] > alloc[B]", include_probabilities = TRUE, seed = 913)
  expect_identical(builds, 2L)
  expect_identical(again, first)
  implicit <- hypothesis(object, "alloc[A] > 0", include_probabilities = TRUE, seed = 913)
  expect_identical(builds, 3L)
  explicit <- hypothesis(object, "alloc[A] > 0", parameter = "mu_alloc",
                         include_probabilities = TRUE, seed = 913)
  expect_identical(builds, 4L)
  expect_identical(attr(implicit, "raw_log_BF"), attr(explicit, "raw_log_BF"))
  hypothesis(object, "alloc[B] > 0", include_probabilities = TRUE, seed = 913)
  expect_identical(builds, 5L)
  builds <- 0L
  quantities <- hypothesis_quantities(object)
  after <- builds
  expect_gt(after, 0L)
  expect_identical(hypothesis_quantities(object), quantities)
  expect_identical(builds, after + after)
  perturbed <- object
  perturbed[["term_map"]][["label"]] <- "another label"
  hypothesis(perturbed, "alloc[A] > alloc[B]", include_probabilities = TRUE, seed = 913)
  expect_identical(builds, after + after + 1L)

  # The plans of the cache are those of a call without one.
  testthat::local_mocked_bindings(
    .hypothesis_model_plan_cache = function(provider = NULL) NULL,
    .package = "BayesTools"
  )
  expect_identical(
    hypothesis(object, "alloc[A] > alloc[B]", include_probabilities = TRUE, seed = 913),
    first
  )
  expect_identical(hypothesis_quantities(object), quantities)
})

test_that("marginal-means statements on several parameters are tested in one call", {

  call <- function(object, statements, ...) {
    hypothesis(object, statements, conditional = FALSE, include_probabilities = TRUE,
               seed = 913, ...)
  }
  original <- BayesTools:::.hypothesis_model_plan_marginal_means_build
  builds   <- 0L
  testthat::local_mocked_bindings(
    .hypothesis_model_plan_marginal_means_build = function(...) {
      builds <<- builds + 1L
      original(...)
    },
    .package = "BayesTools"
  )

  # Region statements are available to single-model and model-averaged
  # objects. Among the posterior draws, 75% and 40%
  # above zero.
  for (model_averaged in c(FALSE, TRUE)) {
    object <- .marginal_means_route_two_parameter_object(model_averaged)
    forward <- call(object, c("alloc[A] > 0", "other[A] > 0"))
    expect_identical(rownames(forward), c("mu_alloc", "mu_other"))
    expect_equal(forward[["posterior_prob_alt"]], c(0.75, 0.40), tolerance = 1e-12)
    alone <- list(
      call(object, "alloc[A] > 0"),
      call(object, "other[A] > 0")
    )
    for (column in c("prior_prob_alt", "posterior_prob_alt", "prior_prob_null", "posterior_prob_null")) {
      expect_equal(
        forward[[column]],
        c(alone[[1L]][[column]], alone[[2L]][[column]]),
        tolerance = 1e-12
      )
    }
    expect_equal(
      attr(forward, "raw_log_BF"),
      c(attr(alone[[1L]], "raw_log_BF"), attr(alone[[2L]], "raw_log_BF")),
      tolerance = 1e-12
    )

    # The rows keep the order of the statements, and the statement numbers.
    reversed <- call(object, c("other[A] > 0", "alloc[A] > 0"))
    expect_identical(rownames(reversed), c("mu_other", "mu_alloc"))
    expect_equal(reversed[["posterior_prob_alt"]], c(0.40, 0.75), tolerance = 1e-12)
    mixed <- call(object, c("alloc[A] > 0", "other[A] > 0", "alloc[A] > -0.5"))
    expect_identical(rownames(mixed), c("mu_alloc (1)", "mu_other", "mu_alloc (3)"))
    expect_equal(mixed[["posterior_prob_alt"]][c(1L, 2L)], c(0.75, 0.40), tolerance = 1e-12)
    expect_equal(
      attr(mixed, "raw_log_BF")[[3L]],
      attr(call(object, "alloc[A] > -0.5"), "raw_log_BF"),
      tolerance = 1e-12
    )
  }

  # Each request builds its own statements even if their order changes.
  object <- .marginal_means_route_two_parameter_object(TRUE)
  builds <- 0L
  call(object, c("alloc[A] > 0", "other[A] > 0"))
  expect_identical(builds, 2L)
  call(object, c("other[A] > 0", "alloc[A] > 0"))
  expect_identical(builds, 4L)
  call(object, "other[A] > 0", parameter = "mu_other")
  expect_identical(builds, 5L)
})


test_that("a parameter that does not hold for a statement is refused with the statement and parameters", {

  mismatch <- c(
    "BayesTools_hypothesis_parameter_mismatch", "BayesTools_hypothesis_statement",
    "error", "condition"
  )
  for (model_averaged in c(FALSE, TRUE)) {
    object <- .marginal_means_route_two_parameter_object(model_averaged)
    requests <- list(
      list("other[A] > 0", "alloc"),
      list("other[A] = 0", "mu_alloc"),
      list(c("alloc[A] > 0", "other[A] > 0"), "alloc"),
      list("alloc[A] > other[A]", "alloc"),
      list("alloc[A] > 0", "other")
    )
    for (request in requests) {
      error <- tryCatch(
        hypothesis(object, request[[1L]], parameter = request[[2L]]),
        error = identity
      )
      expect_identical(
        class(error), mismatch,
        info = paste(request[[1L]], request[[2L]])
      )
    }
    error <- tryCatch(
      hypothesis(object, c("alloc[A] > 0", "other[A] > 0"), parameter = "alloc"),
      error = identity
    )
    expect_identical(
      conditionMessage(error),
      paste0(
        "Statement '`other[A]` > 0' refers to the marginal means of ",
        "'mu_other', but 'parameter' selects 'mu_alloc'. A statement must ",
        "refer to the marginal means of one parameter; omit 'parameter' to ",
        "test statements on different parameters in one call."
      )
    )
    # Statements of the selected parameter are as before.
    expect_identical(
      hypothesis(object, "alloc[A] > 0", parameter = "alloc", seed = 913),
      hypothesis(object, "alloc[A] > 0", seed = 913)
    )
  }
})


test_that("a statement on the marginal means of two parameters is refused without 'parameter' advice", {

  for (model_averaged in c(FALSE, TRUE)) {
    object <- .marginal_means_route_two_parameter_object(model_averaged)
    for (statement in c("alloc[A] > other[A]", "alloc[A] > other[A] vs alloc[A] = other[A]")) {
      error <- tryCatch(hypothesis(object, statement), error = identity)
      expect_identical(
        class(error),
        c("BayesTools_hypothesis_ambiguous", "BayesTools_hypothesis_statement",
          "error", "condition"),
        info = statement
      )
      expect_match(
        conditionMessage(error),
        "references multiple marginal-means parameters (mu_alloc, mu_other), but one statement must refer to the marginal means of one parameter",
        fixed = TRUE
      )
      expect_false(grepl("Specify 'parameter'", conditionMessage(error), fixed = TRUE))

      # With 'parameter' the statement still names two parameters, and
      # omitting 'parameter' does not help: the message is the same, under
      # the class of the mismatch with the selected parameter.
      for (parameter in c("alloc", "mu_other")) {
        selected <- tryCatch(
          hypothesis(object, statement, parameter = parameter),
          error = identity
        )
        expect_identical(
          class(selected),
          c("BayesTools_hypothesis_parameter_mismatch", "BayesTools_hypothesis_statement",
            "error", "condition"),
          info = paste(statement, parameter)
        )
        expect_identical(
          conditionMessage(selected), conditionMessage(error),
          info = paste(statement, parameter)
        )
        expect_false(grepl("omit 'parameter'", conditionMessage(selected), fixed = TRUE))
      }
    }
  }
})


test_that("an unknown name in a marginal-means request is named in the refusal", {

  object <- .marginal_means_route_two_parameter_object(model_averaged = FALSE)
  for (statements in list(
    "zz[A] > 0", c("alloc[A] > 0", "zz[A] > 0"), c("zz[A] > 0", "alloc[A] > 0")
  )) {
    error <- tryCatch(hypothesis(object, statements), error = identity)
    expect_identical(
      class(error),
      c("BayesTools_hypothesis_statement", "BayesTools_parameter_not_found",
        "BayesTools_parameter_resolution_error", "error", "condition"),
      info = paste(statements, collapse = " | ")
    )
    expect_identical(error[["alias"]], "zz")
    expect_match(
      conditionMessage(error), "The name 'zz' is not a marginal-means quantity.",
      fixed = TRUE
    )
    expect_true(all(
      c("alloc", "other", "mu_alloc", "mu_other") %in% error[["available"]]
    ))
    expect_false("zz" %in% error[["available"]])
  }

  # several unknown names of one statement are all named
  error <- tryCatch(hypothesis(object, "yy[A] > zz[A]"), error = identity)
  expect_identical(error[["alias"]], "yy")
  expect_match(
    conditionMessage(error),
    "The names 'yy', 'zz' are not marginal-means quantities.",
    fixed = TRUE
  )
  expect_s3_class(error, "BayesTools_parameter_not_found")
})


test_that("statements on several marginal means are planned one by one", {

  object <- .marginal_means_route_two_parameter_object(model_averaged = TRUE)

  # Point statements on several marginal means, and point and region
  # statements, share a request: each statement is planned on the conditional
  # posterior of its own marginal mean.
  for (statements in list(
    c("alloc[A] = 0", "other[A] = 0"),
    c("alloc[A] = 0", "other[A] > 0"),
    c("alloc[A] = 0", "alloc[B] = 0")
  )) {
    for (statement in statements) {
      plan <- engine_plan_marginal_means(object, statement)
      expect_identical(plan[["inference_type"]], "conditional", info = statement)
      expect_null(plan[["refusal"]], info = statement)
    }
  }

  # The rows of a request are those of its statements tested one at a time.
  statements <- c("alloc[A] > 0.5", "other[A] > 0.5", "alloc[B] > -1")
  together   <- suppressWarnings(hypothesis(object, statements, seed = 913))
  alone      <- lapply(statements, function(statement) {
    suppressWarnings(hypothesis(object, statement, seed = 913))
  })
  expect_identical(
    attr(together, "raw_log_BF"),
    vapply(alone, function(result) attr(result, "raw_log_BF"), numeric(1))
  )
})


test_that("the settings of a density method are validated after the statements of marginal means", {

  object <- .marginal_means_route_test_object(model_averaged = FALSE)
  # settings of a method that has none
  expect_error(
    hypothesis(object, "alloc[A] > 0", density_method = "KDE",
               density_control = list(foo = 1)),
    "'density_control' is only used when 'density_method' is 'qCMDE' or 'IWMDE'.",
    fixed = TRUE
  )
  # and unrecognized settings of an ordinate method, also for a region
  expect_error(
    hypothesis(object, "alloc[A] > 0", density_method = "qCMDE",
               density_control = list(foo = 1)),
    "'density_control' contains unrecognized setting(s): 'foo'.",
    fixed = TRUE
  )
  # a statement the plans refuse is reported before the settings
  expect_error(
    hypothesis(object, "alloc[A] * alloc[B] = 0", density_method = "KDE",
               density_control = list(foo = 1)),
    class = "BayesTools_hypothesis_statement"
  )
})

test_that("a marginal inference, its level blocks and its source stay together", {

  set.seed(12)
  means <- function(independent) {
    source <- review_factor_replay(c("a", "b"), "treatment", independent = independent,
                                   distribution = "normal")
    marginal_means(source, bf = FALSE, n_samples = 128L, density_method = "KDE")
  }
  first <- means(FALSE)
  other <- means(TRUE)
  restored <- unserialize(serialize(first, NULL))
  test <- function(x) hypothesis(x, "g[a] > g[b]", conditional = FALSE,
                                 density_method = "KDE", seed = 49)
  expect_identical(attr(test(restored), "raw_log_BF"), attr(test(first), "raw_log_BF"))
  expect_identical(marginal_grid(restored, "g"), marginal_grid(first, "g"))

  # Serializing a whole result keeps its links. A separately loaded source
  # has the same numerical generation but cannot vouch for these draws.
  swapped <- first
  swapped$source_object <- restored$source_object
  expect_error(test(swapped), class = "RoBMA_refit_required")
  swapped <- first
  swapped$inference <- other$inference
  expect_error(test(swapped), class = "RoBMA_refit_required")
  expect_error(summary(swapped, bf = FALSE), class = "RoBMA_refit_required")
  expect_error(prepare_plot(swapped, "marginal_means", parameter = "g"), class = "RoBMA_refit_required")
  swapped <- first
  swapped$inference$inference$mu_g$b <- 123
  expect_error(summary(swapped, bf = TRUE), class = "RoBMA_refit_required")
  swapped <- first
  swapped$inference$averaged$mu_g <- other$inference$averaged$mu_g
  expect_error(test(swapped), class = "RoBMA_refit_required")
  swapped <- first
  swapped$inference$conditional$mu_g$b <- other$inference$conditional$mu_g$b
  expect_error(BayesTools::hypothesis_provider(swapped), class = "RoBMA_refit_required")

  # In-place edits retain the level's metadata. Verify the numeric payload
  # when computing a statistic for this term, even for a single-level test.
  changed <- first
  leaf <- changed$inference$averaged$mu_g$b
  leaf[] <- rev(as.numeric(leaf))
  changed$inference$averaged$mu_g$b <- leaf
  # Planning reads the atom metadata before execution and catches this edit.
  expect_error(hypothesis(changed, "g[b] > 0", density_method = "KDE"),
               class = "BayesTools_stale_metadata")
  expect_error(summary(changed, bf = FALSE), class = "BayesTools_incompatible_population")
  expect_error(prepare_plot(changed, "marginal_means", parameter = "g"),
               class = "BayesTools_incompatible_population")
})
