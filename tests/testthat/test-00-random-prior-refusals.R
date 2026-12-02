context("Random-effect priors that the constructors refuse")

# RoBMA derives allocated SDs (their samples, pooled and marginalized SDs,
# qCMDE/IWMDE targets and print_prior() formulas) with the multiplier of
# gate_action = "remove", so a user's allocation that redistributes the
# variance of closed components is refused when the prior is accepted, in
# every constructor family, also as a child connected through allocation_ref().
# Only the prior construction is checked (no fitting).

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
