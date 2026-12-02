context("Random-effect priors that the constructors refuse")

# RoBMA derives allocated SDs (their samples, pooled and marginalized SDs,
# qCMDE/IWMDE targets and print_prior() formulas) with the multiplier of
# gate_action = "remove", so a user's allocation that redistributes the
# variance of closed components is refused when the prior is accepted, in
# every constructor family, also as a child connected through allocation_ref(),
# and update() does not extend a fit that stores one.
# BayesTools refuses a 'multiply_by' attribute on a random-effect prior that
# the model uses. Only the prior construction is checked (no fitting).

test_that("a redistributing variance allocation is refused by every .mv constructor family", {

  dat <- data.frame(
    yi    = c(0.10, 0.25, 0.15, 0.30, 0.05, 0.20, 0.12, 0.28),
    vi    = rep(0.04, 8),
    study = factor(rep(c("s1", "s2"), each = 4)),
    lab   = factor(rep(c("l1", "l1", "l2", "l2"), 2)),
    site  = factor(rep(c("t1", "t2"), 4))
  )
  sd      <- BayesTools::prior("normal", list(0, 0.5), truncation = list(0, Inf))
  weights <- BayesTools::prior("dirichlet", list(alpha = c(1, 1)))
  gates   <- list(study = BayesTools::prior("spike", list(location = 0.5)))
  flat <- function(gate_action) {
    BayesTools::random_variance_allocation(
      name = "h", terms = c(study = "study", lab = "lab"), sd = sd,
      weights = weights, inclusion = gates, gate_action = gate_action
    )
  }
  # the redistributing allocation is the child of 'root'
  nested <- function(gate_action) {
    list(
      BayesTools::random_variance_allocation(
        name = "root", terms = c(pool = "pool", site = "site"), sd = sd,
        weights = weights
      ),
      BayesTools::random_variance_allocation(
        name = "split", terms = c(study = "study", lab = "lab"),
        parent = BayesTools::allocation_ref("root", "pool"),
        weights = weights, inclusion = gates, gate_action = gate_action
      )
    )
  }
  cases <- list(
    flat   = list(allocation = flat, name = "h",
                  random = list(study = ~ 1 | study, lab = ~ 1 | lab)),
    nested = list(allocation = nested, name = "split",
                  random = list(study = ~ 1 | study, lab = ~ 1 | lab, site = ~ 1 | site))
  )
  common <- list(yi = quote(yi), V = quote(vi), data = dat, measure = "GEN",
                 prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE)

  for (case in cases) {
    message <- paste0(
      "The random-effect variance allocation '", case[["name"]], "' in ",
      "'prior_heterogeneity' uses 'gate_action = \"redistribute\"', which is ",
      "unavailable in RoBMA. RoBMA supports only 'gate_action = \"remove\"' in ",
      "'random_variance_allocation()'."
    )
    for (constructor in c("brma.mv", "BMA.mv", "RoBMA.mv")) {
      args <- c(common, list(
        random              = case[["random"]],
        prior_heterogeneity = BayesTools::prior_random(
          allocation = case[["allocation"]]("redistribute")
        )
      ))
      expect_error(do.call(constructor, args), message, fixed = TRUE,
                   class = "RoBMA_prior_gate_action")
      expect_error(do.call(constructor, args), class = "RoBMA_prior_error")
    }

    # the same allocation removing the variance of closed components is
    # accepted by the single-model constructor (the model-averaging ones
    # refuse any user-supplied allocation, whatever its gate action)
    removing <- do.call(brma.mv, c(common, list(
      random              = case[["random"]],
      prior_heterogeneity = BayesTools::prior_random(
        allocation = case[["allocation"]]("remove")
      )
    )))
    expect_s3_class(removing, "brma.mv")
    expect_error(
      do.call(BMA.mv, c(common, list(
        random              = case[["random"]],
        prior_heterogeneity = BayesTools::prior_random(
          allocation = case[["allocation"]]("remove")
        )
      ))),
      "cannot add component gates to a user-supplied random-effect scale architecture",
      fixed = TRUE
    )
  }
})


test_that("update() does not extend a stored allocation that redistributes closed gates", {

  # Such fits come only from development builds before the constructors refused
  # the allocation. update() checks the stored prior before it extends the
  # chains, so a prior-only object whose stored allocation is edited reaches the
  # check without a fitted model.
  dat <- data.frame(
    yi    = c(0.10, 0.25, 0.15, 0.30, 0.05, 0.20, 0.12, 0.28),
    vi    = rep(0.04, 8),
    study = factor(rep(c("s1", "s2"), each = 4)),
    lab   = factor(rep(c("l1", "l1", "l2", "l2"), 2))
  )
  allocation <- BayesTools::random_variance_allocation(
    name = "h", terms = c(study = "study", lab = "lab"),
    sd = BayesTools::prior("normal", list(0, 0.5), truncation = list(0, Inf)),
    weights = BayesTools::prior("dirichlet", list(alpha = c(1, 1))),
    inclusion = list(study = BayesTools::prior("spike", list(location = 0.5)))
  )
  message <- paste0(
    "The fitted model's random-effect variance allocation 'h' uses ",
    "'gate_action = \"redistribute\"', which is unavailable in RoBMA, so the fit ",
    "cannot be extended. Refit the model with 'gate_action = \"remove\"' in ",
    "'random_variance_allocation()'."
  )

  # one allocation is stored as the allocation, several as a list
  for (stored in list(allocation, list(allocation))) {
    object <- brma.mv(
      yi = yi, V = vi, data = dat, measure = "GEN",
      random = list(study = ~ 1 | study, lab = ~ 1 | lab),
      prior_heterogeneity = BayesTools::prior_random(allocation = stored),
      prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE
    )
    # the stored "remove" passes the check and stops for the missing fit
    expect_error(update(object, sample_extend = 10L),
                 "'object' does not contain a fitted model to extend.", fixed = TRUE)

    edited <- object[["priors"]][["random"]][["allocation"]]
    if (inherits(edited, "random_variance_allocation")) {
      edited[["gate_action"]] <- "redistribute"
    } else {
      edited[[1L]][["gate_action"]] <- "redistribute"
    }
    object[["priors"]][["random"]][["allocation"]] <- edited
    expect_error(update(object, sample_extend = 10L), message, fixed = TRUE,
                 class = "RoBMA_prior_gate_action")
    expect_error(update(object, sample_extend = "auto"), class = "RoBMA_prior_error")
    # a refusal that asks for a refit carries the shared refit classes
    expect_error(update(object, sample_extend = 10L), class = "RoBMA_refit_required")
    expect_error(update(object, sample_extend = 10L), class = "BayesTools_refit_required")
  }
})


test_that("a multiply_by attribute on a random-effect SD prior that the model uses is refused", {

  dat <- data.frame(
    yi = c(0.10, 0.25, 0.15, 0.30, 0.05, 0.20),
    vi = rep(0.04, 6),
    x  = c(-1, -0.5, 0, 0.5, 1, 1.5),
    id = factor(rep(c("s1", "s2", "s3"), each = 2))
  )
  sd <- BayesTools::prior("normal", list(0, 0.5), truncation = list(0, Inf))
  attr(sd, "multiply_by") <- "mu_intercept"
  common <- list(yi = quote(yi), V = quote(vi), data = dat, measure = "GEN",
                 mods = ~ x, random = ~ 1 | id, prior_unit_information_sd = 1,
                 only_priors = TRUE, silent = TRUE)

  # through a complete prior_random() and through the SD prior RoBMA completes
  expect_error(
    do.call(brma.mv, c(common, list(prior_heterogeneity = BayesTools::prior_random(sd = sd)))),
    class = "BayesTools_random_effects_multiply_by"
  )
  for (constructor in c("brma.mv", "BMA.mv", "RoBMA.mv")) {
    expect_error(
      do.call(constructor, c(common, list(prior_heterogeneity = sd))),
      class = "BayesTools_random_effects_multiply_by"
    )
  }
  # without the attribute, the same prior is accepted
  attr(sd, "multiply_by") <- NULL
  expect_s3_class(do.call(brma.mv, c(common, list(prior_heterogeneity = sd))), "brma.mv")
})
