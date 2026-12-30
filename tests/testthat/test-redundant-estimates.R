# All pairwise contrasts of two studies with three arms
.arm_contrasts <- function() {
  arms <- matrix(c(-1, 1, 0, -1, 0, 1, 0, -1, 1), 3, byrow = TRUE)
  effects <- c(.1, -.2, .3, .15, .05, -.1)
  list(y = c(arms %*% effects[1:3], arms %*% effects[4:6]), V = kronecker(diag(2), arms %*% diag(c(.02, .03, .025)) %*% t(arms)),
       data = data.frame(id = 1:6, study = rep(1:2, each = 3), b = rep(c(1, 0, -1), 2), c = rep(c(0, 1, 1), 2)))
}

test_that("redundant estimates are refused if the posterior is improper and give a warning otherwise", {
  d <- .arm_contrasts()
  half <- function(distribution, parameters) prior(distribution, parameters, list(0, Inf))
  declare <- function(..., rows = 1:6, y = d$y, V = d$V, f = brma.mv, random = ~ 1 | id) {
    f(yi = y[rows], V = V[rows, rows], data = d$data[rows, ], random = random, measure = "GEN", prior_unit_information_sd = 1,
      standardize_continuous_predictors = FALSE, only_priors = TRUE, silent = TRUE, ...)
  }
  refused <- function(...) expect_error(declare(...), "posterior is improper", class = "RoBMA_input_error")
  warned <- function(...) expect_warning(expect_s3_class(declare(...), "only_priors.brma"), "redundant", class = "RoBMA_redundant_warning")
  normal <- half("normal", list(0, .5))
  refused(prior_heterogeneity = normal)
  refused(prior_heterogeneity = normal, mods = ~ 0 + b + c)
  refused(prior_heterogeneity = half("cauchy", list(0, .5)))
  refused(prior_heterogeneity = half("normal", list(.5, .2)))
  refused(prior_heterogeneity = normal, scale = ~ b)
  refused(prior_heterogeneity = normal, random = ~ 1 | study / id)
  # two redundant estimates, the density next to zero is of the order tau
  refused(prior_heterogeneity = prior("gamma", list(2, 5)), mods = ~ 0 + b + c)
  warned(prior_heterogeneity = prior("gamma", list(3, 5)), mods = ~ 0 + b + c)
  warned(prior_heterogeneity = prior("lognormal", list(-2, 2)))
  warned(prior_heterogeneity = prior("invgamma", list(1, .15)), random = ~ 1 | study / id)
  warned(random = list(~ re(1 | study, name = "a"), ~ re(1 | id, name = "b")),
         prior_heterogeneity = prior_random(a = random_block(sd = normal), b = random_block(sd = normal)))
  # rounded estimates
  warned(prior_heterogeneity = normal, y = round(d$y * 1.111, 2))
  # the effect explains the constraint of a single study unless it is excluded
  warned(prior_heterogeneity = normal, rows = 1:3)
  refused(prior_heterogeneity = normal, prior_heterogeneity_null = NULL, rows = 1:3, f = BMA.mv)
  warned(prior_heterogeneity = normal, prior_heterogeneity_null = NULL, prior_effect_null = prior("normal", list(0, .1)), rows = 1:3, f = BMA.mv)
  # without the redundant estimates, or with estimates that do not satisfy the constraints
  expect_no_warning(declare(prior_heterogeneity = normal, rows = c(1, 2, 4, 5)))
  different <- d$y + c(0, 0, .3, 0, 0, 0)
  warned(prior_heterogeneity = normal, y = different)
  # the random effect of a study does not separate duplicated estimates
  duplicated <- function(random, ..., yi = c(.1, .1, .3, .2), f = brma.mv) {
    f(yi = yi, V = kronecker(diag(c(.02, .03)), matrix(c(1, 1, 1, 1), 2)) + diag(c(0, 0, .01, .01)),
            data = data.frame(id = 1:4, study = c(1, 1, 2, 2), arm = 1:4), random = random, ..., measure = "GEN", prior_unit_information_sd = 1,
            only_priors = TRUE, silent = TRUE)
  }
  expect_error(duplicated(~ 1 | study), "singular for any heterogeneity", class = "RoBMA_input_error")
  expect_error(duplicated(~ 1 | id), "posterior is improper", class = "RoBMA_input_error")
  expect_error(duplicated(~ 1 | study, scale = ~ arm > 2), "singular for any heterogeneity", class = "RoBMA_input_error")
  expect_no_error(suppressWarnings(duplicated(~ 1 | study, scale = ~ arm, yi = c(.1, .4, .3, .2))))
  expect_error(duplicated(~ 1 | study, scale = ~ arm, yi = c(.1, .4, .3, .2), prior_heterogeneity_null = NULL, f = BMA.mv), "slope of the scale is excluded",
               class = "RoBMA_input_error")
  scales <- data.frame(id = 1:8, study = rep(1:4, each = 2), x1 = c(1, 0, 0, 1, 0, 1, 0, 1), x2 = c(1, 0, 0, 0, 1, 0, 1, 1), x3 = c(0, 1, 0, 0, 0, 1, 1, 1))
  V <- kronecker(diag(c(.02, .03, .04, .05)), matrix(1, 2, 2)) + diag(c(0, 0, rep(.01, 6)))
  scales <- cbind(scales, z1 = c(5, 2, 1, 2, 4, 3, 3, 1), z2 = c(3, 5, 3, 4, 2, 1, 2, 3), age = c(69, 28, 40, 44, 55, 26, 38, 53), arm = c(0, 1, 1, 0, 1, 0, 0, 1))
  scaled <- function(scale, ...) {
    brma.mv(yi = c(.1, .4, .3, .2, -.1, .4, .1, .2), V = V, data = scales, random = ~ 1 | study, scale = scale, measure = "GEN",
            prior_unit_information_sd = 1, standardize_continuous_predictors = FALSE, only_priors = TRUE, silent = TRUE, ...)
  }
  for (scale in c(~ x1 + x2 + x3, ~ x3 + x2 + x1, ~ z1 + z2 + x3, ~ x3 + z2 + z1)) expect_warning(scaled(scale), class = "RoBMA_redundant_warning")
  either <- function(value) BayesTools::prior_mixture(list(prior("point", list(-value)), prior("point", list(value))))
  for (scale in c(~ age + arm, ~ arm + age)) expect_warning(scaled(scale, prior_scale = list(age = either(.01), arm = either(.5))), class = "RoBMA_redundant_warning")

  # the Jeffreys priors
  flat <- prior_jeffreys("location")
  scale <- prior_jeffreys("scale")
  refused(prior_effect = flat, prior_heterogeneity = normal)
  refused(prior_effect = flat, prior_heterogeneity = scale)
  refused(prior_effect = flat, prior_heterogeneity = scale, rows = 1:3)
  refused(prior_effect = prior("normal", list(0, 1), list(0, Inf)), prior_heterogeneity = scale, rows = 1:3)
  warned(prior_effect = flat, prior_heterogeneity = scale, y = different)

  # every publication bias model is checked on its own
  V <- d$V * rep(c(1, 2), each = 3)
  average <- function(cond, ...) cond(..., V = V, f = RoBMA.mv, prior_heterogeneity_null = NULL)
  for (type in c("PP", "PSMA")) {
    average(refused, prior_effect_null = NULL, prior_heterogeneity = normal, model_type = type)
    average(refused, prior_heterogeneity = normal, model_type = type, y = d$y + c(0, .2, 0, 0, .2, 0))
    average(warned, prior_heterogeneity = normal, model_type = type, y = different)
  }
  warned(prior_heterogeneity = normal, V = V, f = bPET.mv)
  # a value of the effect with a prior probability
  zero <- prior("point", list(0))
  slab <- prior("normal", list(0, 1))
  refused(prior_effect = list(slab, zero), prior_effect_null = NULL, prior_heterogeneity = normal, prior_heterogeneity_null = NULL, rows = 1:5, f = BMA.mv)
  warned(prior_effect = slab, prior_heterogeneity = normal, rows = 1:5)
  # the coefficients of a factor are included together
  arms <- c(d$y[1:3], d$y[1:3] + .1 * c(1, 1, 1), d$y[1:3] + c(0, 0, .3))
  factors <- function(cond, y, ...) {
    data <- data.frame(id = 1:9, type = gl(3, 3))
    V <- kronecker(diag(c(1, 2, 3)), d$V[1:3, 1:3])
    cond(BMA.mv(yi = y, V = V, data = data, random = ~ 1 | id, mods = ~ type, measure = "GEN", prior_unit_information_sd = 1,
                prior_heterogeneity = normal, prior_heterogeneity_null = NULL, only_priors = TRUE, silent = TRUE))
  }
  factors(function(x) expect_warning(x, class = "RoBMA_redundant_warning"), arms)
  # and each has its own component of a mixture
  points <- BayesTools::prior_mixture(list(prior("point", list(-.1)), prior("point", list(.1))))
  expect_error(brma.mv(yi = d$y, V = d$V, data = data.frame(id = 1:6, type = factor(c("B", "A", "C", "A", "A", "A"))), random = ~ 1 | id, mods = ~ type,
                       set_contrast_factor_predictors = "treatment", measure = "GEN", prior_unit_information_sd = 1, prior_mods = list(type = points),
                       prior_heterogeneity = normal, only_priors = TRUE, silent = TRUE), "posterior is improper", class = "RoBMA_input_error")
  factors(function(x) expect_error(x, "posterior is improper", class = "RoBMA_input_error"), rep(d$y[1:3], 3))
  # the heterogeneity cannot be zero
  expect_error(declare(prior_heterogeneity = list(normal, zero), prior_heterogeneity_null = NULL, y = different, f = BMA.mv), "nonsingular")
  # constraints outside the prior of the effect, or where its density is zero
  outside <- rep(c(.13, .37, .23), 2)
  refused(prior_effect = slab, prior_heterogeneity = normal, y = outside)
  warned(prior_effect = normal, prior_heterogeneity = normal, y = outside)
  warned(prior_effect = prior("moment", list(.5)), prior_heterogeneity = normal)
  expect_warning(declare(prior_effect = normal, prior_heterogeneity = scale, y = outside, rows = 1:3), class = "RoBMA_redundant_warning")
  # a slope that is multiplied by the heterogeneity vanishes
  multiplied <- slab
  attr(multiplied, "multiply_by") <- "tau"
  refused(prior_heterogeneity = normal, V = V, mods = ~ b, prior_mods = list(b = multiplied))
  # correlated random effects
  d$data$a <- rep(c(0, 1, 0), 2)
  warned(prior_heterogeneity = normal, random = ~ us(1 + a | study), rows = 1:5)
  warned(prior_heterogeneity = normal, random = ~ us(1 + a | study), y = different)
})

test_that("the size of the random effects of other studies does not make a study redundant", {
  day <- c(1, 1, 1, 30, 90, 365, 1095, 1825)
  d <- data.frame(day = day, day2 = day^2, logday = log(day), x = c(rep(-10, 3), 0, 0, 5, 5, 15), study = c(1, 1, 1, 2:6), id = 1:8)
  V <- diag(.04, 8)
  V[1:3, 1:3] <- .02 * matrix(c(2, 1, -1, 1, 2, 1, -1, 1, 2), 3)
  y <- c(.1, .3, .2, .1, .2, .3, .1, .2)
  declare <- function(random, ...) {
    suppressWarnings(brma.mv(yi = y, V = V, data = d, random = random, ..., measure = "GEN", prior_unit_information_sd = 1,
                             standardize_continuous_predictors = FALSE, only_priors = TRUE, silent = TRUE), classes = "RoBMA_redundant_warning")
  }
  expect_no_error(declare(~ id(1 + day + day2 | study)))
  expect_no_error(declare(~ id(1 + day + day2 | study), scale = ~ logday, prior_scale = list(logday = prior("point", list(-2)))))
  expect_no_error(declare(~ 1 | id, scale = ~ x, prior_scale = list(x = prior("point", list(1)))))
  # different random effects of the same study, and estimates without a random effect
  d$active <- c(0, rep(1, 7))
  d$logactive <- c(20, rep(0, 7))
  expect_no_error(declare(~ 0 + active | id, scale = ~ logactive, prior_scale = list(logactive = prior("point", list(1)))))
  expect_no_error(declare(~ 0 + I(active * 1e-9) | id))
  for (outcomes in c(5, 8)) {
    n <- 3 + outcomes
    doses <- data.frame(dose = c(3e5, 6e5, 3e5, rep(1e4, outcomes)), study = rep(1:2, c(3, outcomes)), id = seq_len(n))
    W <- diag(.04, n)
    W[1:3, 1:3] <- V[1:3, 1:3]
    expect_no_error(suppressWarnings(brma.mv(
      yi = rep(c(.1, .3, .2), length.out = n), V = W, data = doses, random = list(~ 1 | id, ~ 0 + dose | study), measure = "GEN",
      prior_unit_information_sd = 1, standardize_continuous_predictors = FALSE, only_priors = TRUE, silent = TRUE), classes = "RoBMA_redundant_warning"))
  }
  # very different variances of the studies are the same constraints for the likelihood
  wide <- data.frame(id = 1:50)
  expect_no_error(suppressWarnings(brma.mv(yi = rep(c(.1, .3), 25), V = diag(c(1e-10, rep(1, 48), 2500)), data = wide, random = ~ 1 | id, measure = "GEN",
                                           prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE), classes = "RoBMA_redundant_warning"))
  arms <- matrix(c(-1, 1, 0, -1, 0, 1, 0, -1, 1), 3, byrow = TRUE)
  mixed <- matrix(0, 8, 8)
  mixed[1:2, 1:2] <- .002
  mixed[3:5, 3:5] <- arms %*% diag(c(.02, .03, .025)) %*% t(arms)
  mixed[6:8, 6:8] <- diag(c(.2, .3, .4)^2)
  expect_equal(ncol(.sampling_constraints(mixed + diag(.Machine$double.eps, 8))), 2)
  # correlated random effects of close sites
  sites <- data.frame(site = rep(1:6, each = 3))
  R <- exp(-.5 * (outer(1:6, 1:6, "-") / 5)^2)
  dimnames(R) <- list(1:6, 1:6)
  W <- kronecker(diag(6), arms %*% diag(c(.02, .03, .025)) %*% t(arms))
  expect_no_error(suppressWarnings(brma.mv(yi = sin(1:18) / 5, V = W, data = sites, random = ~ 1 | site, R = list(site = R), mods = ~ site,
                                           measure = "GEN", prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE), classes = "RoBMA_redundant_warning"))
  # redundant contrasts of a rounded covariance without a random effect
  four <- rbind(cbind(arms, 0), c(-1, 0, 0, 1))
  W <- diag(.04, 8)
  W[1:4, 1:4] <- signif(four %*% diag(1 / c(800, 1200, 1400, 1600)) %*% t(four), 12)
  expect_equal(ncol(.sampling_constraints(W)), 1)
  expect_error(brma.mv(yi = c(.1, .3, .5, .2, -.5, -.6, -.7, -.8), V = W, data = data.frame(id = 1:8, last = rep(0:1, c(3, 5))), random = ~ 0 + last | id, standardize_continuous_predictors = FALSE,
                       measure = "GEN", prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE), "singular for any", class = "RoBMA_input_error")
  # the precision of other studies does not matter
  W <- diag(4, 8)
  W[1:3, 1:3] <- arms %*% diag(c(.02, .03, .025)) %*% t(arms)
  W[4:6, 4:6] <- 1e-5 * (arms %*% diag(c(2, 3, 2.5)) %*% t(arms) + diag(1e-6, 3))
  expect_equal(ncol(.sampling_constraints(W)), 1)
  # the contrasts of the first study have one estimate too many for the slope
  d$other <- c(1, -1, -2, day[-(1:3)])
  expect_error(declare(~ id(0 + other | study)), "singular", class = "RoBMA_input_error")
})

test_that("the check of redundant estimates does not depend on units, rounding, or the order of the estimates", {
  normal <- prior("normal", list(0, .5), list(0, Inf))
  declare <- function(y, V, data, random, ...) {
    brma.mv(yi = y, V = V, data = data, random = random, measure = "GEN", prior_unit_information_sd = 1, prior_heterogeneity = normal,
            only_priors = TRUE, silent = TRUE, ...)
  }
  warned <- function(...) expect_warning(declare(...), "redundant", class = "RoBMA_redundant_warning")
  joined <- function(V, others) {
    W <- diag(.04, nrow(V) + others)
    W[seq_len(nrow(V)), seq_len(nrow(V))] <- V
    W
  }
  # four arms, whose constraints can have small weights of some estimates
  arms <- rbind(c(-1, 1, 0, 0), c(-1, 0, 1, 0), c(-1, 0, 0, 1), c(0, -1, 1, 0), c(0, -1, 0, 1))
  V <- joined(arms %*% diag(1 / c(40, 75, 75, 60)) %*% t(arms), 3)
  d <- data.frame(id = 1:8, study = c(rep(1, 5), 2:4), b = c(arms[, 2], 1, 0, -1))
  y <- c(arms %*% c(.1, .3, -.2, .4), .2, .1, .4)
  for (rows in list(1:8, c(2, 1, 3:8))) {
    expect_error(declare(y[rows], V[rows, rows], d[rows, ], ~ 1 | id, mods = ~ b), "posterior is improper", class = "RoBMA_input_error")
  }
  # two random effects that vary the same constraint
  V <- joined(arms %*% diag(1 / c(25, 35, 45, 35)) %*% t(arms), 3)
  d$x <- c(.001 + arms[, 2], 1.005, .5, -.5)
  expect_error(declare(y + c(.2, 0, .1, 0, 0, 0, 0, 0), V, d, ~ id(1 + x | study), standardize_continuous_predictors = FALSE),
               "singular for any", class = "RoBMA_input_error")

  # the units and the order of the predictors of the scale
  cycle <- rbind(c(-1, 1, 0, 0), c(-1, 0, 1, 0), c(0, -1, 0, 1), c(0, 0, -1, 1))
  V <- joined(cycle %*% diag(1 / c(40, 75, 75, 60)) %*% t(cycle), 4)
  d <- data.frame(study = c(rep(1, 4), 2:5), x = rep(0:1, 4), z = rep(0:1, each = 2, 2), dose = c(10, 11, 12, 11, 0, 50, 100, 150))
  y <- c(.1, .4, .2, .3, .1, .2, .3, .4)
  for (scale in list(~ dose + x + z, ~ x + z + dose, ~ I(dose / 1000), ~ I(dose + 2000))) for (standardize in c(TRUE, FALSE)) {
    warned(y, V, d, ~ 1 | study, scale = scale, standardize_continuous_predictors = standardize)
  }

  # nearly equal effects of the second study do not add an error to the first study
  pairs <- rbind(arms, c(0, 0, -1, 1))
  four <- pairs[c(1, 2, 5, 6), ]
  V <- joined(tcrossprod(arms) / 32, 10)
  V[6:9, 6:9] <- tcrossprod(four) / 32
  effects <- c(0, .1, .3, .5)
  d <- data.frame(study = c(rep(1, 5), rep(2, 4), 3:8), x = c(1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 1, 0),
                  dose = c(10, 11, 12, 10, 11, 23, 24, 25, 24, 10, 15, 12, 20, 25, 18), age = c(60, 59, 58, 60, 59, 47, 46, 45, 46, 45, 50, 56, 60, 52, 55))
  y <- c(arms %*% effects + c(.2, 0, .1, 0, 0), four %*% effects + c(.2, 0, 0, 0), .1, .2, .45, .33, .2, -.12)
  warned(y, V, d, ~ id(1 + x | study), scale = ~ dose + age)
  # also if both studies share another random effect
  d$paper <- c(rep(1, 9), 2:7)
  warned(y, V, d, list(~ 1 | paper, ~ id(1 + log(dose) | study)))
  # slopes that nearly cancel out for the first study
  V <- joined(tcrossprod(four) / 32, 9)
  V[5:7, 5:7] <- tcrossprod(arms[c(1, 2, 4), 1:3]) / 32
  d <- data.frame(study = c(rep(1, 4), rep(2, 3), 3:8), age = c(25, 26, 27, 26, rep(68, 3), 55, 60, 67, 62, 54, 49),
                  women = c(75, 74, 73, 74, rep(29, 3), 72, 65, 58, 66, 68, 70))
  for (scale in list(~ age + women, ~ women + age)) {
    warned(c(.1, .3, .5, .25, .1, .3, .4, .1, .2, .3, .1, -.1, .4), V, d, ~ 1 | study, scale = scale)
  }

  # one slope removes the random effect from the contrasts of the first study
  three <- arms[c(1, 2, 4), 1:3]
  V <- joined(three %*% diag(1 / c(32, 32, 32)) %*% t(three), 9)
  V[4:6, 4:6] <- three %*% diag(1 / c(100, 150, 200)) %*% t(three)
  d <- data.frame(study = c(1, 1, 1, 2, 2, 2, 3:8), dose = c(1, 2, 1, .5, 1, .5, rep(c(.5, 1, 1.5), 2)))
  y <- c(.125, .375, .25, .15, .25, .15, .1, -.2, .3, .25, .4, .15)
  slope <- function(random) declare(y, V, d, random, mods = ~ 0 + dose, scale = ~ dose, standardize_continuous_predictors = FALSE)
  expect_warning(slope(~ 1 | study), "redundant", class = "RoBMA_redundant_warning")
  # also with more models than are checked one by one
  noise <- paste0("m", 1:9)
  d[noise] <- lapply(1:9, function(i) c(rep(0, 6), sin(i * 1:6)))
  expect_warning(BMA.mv(yi = y, V = V, data = d, random = ~ 1 | study, mods = reformulate(c("dose", noise)), scale = ~ dose, measure = "GEN",
                        prior_unit_information_sd = 1, prior_heterogeneity = normal, prior_heterogeneity_null = NULL, prior_scale_null = list(dose = NULL),
                        standardize_continuous_predictors = FALSE, only_priors = TRUE, silent = TRUE), "redundant", class = "RoBMA_redundant_warning")
  # also with correlated random slopes
  d <- data.frame(study = c(1, 1, 1, 2:7), x = c(50, 50, 50, 30, 70, 20, 80, 10, 90.001), z = c(50, 50, 50, 20, 80, 30, 70, 10, 89.999))
  warned(c(.1, .3, .4, .1, .2, .3, .4, .1, .2), V[c(1:3, 7:12), c(1:3, 7:12)], d, ~ 1 + x + z | study)
})

test_that("the zero SD of one coefficient does not make the heterogeneity zero", {
  d <- .arm_contrasts()
  d$data$b <- as.numeric(seq_along(d$y) %% 3 == 2)
  d$data$c <- 1 - d$data$b
  zero <- prior("point", list(0))
  positive <- prior("uniform", list(.1, .4))
  declare <- function(random, first, second, ...) {
    brma.mv(yi = d$y + c(0, 0, .3, 0, 0, 0), V = d$V, data = d$data, random = random, measure = "GEN", prior_unit_information_sd = 1,
            prior_heterogeneity = prior_random(id = random_block(terms = list(b = first, c = second)), ...), only_priors = TRUE, silent = TRUE)
  }
  for (random in c(~ diag(0 + b + c | id), ~ diag(0 + c + b | id))) {
    expect_warning(declare(random, zero, positive), class = "RoBMA_redundant_warning")
    expect_warning(declare(random, positive, zero), class = "RoBMA_redundant_warning")
    expect_error(declare(random, zero, zero), "zero-heterogeneity", class = "RoBMA_input_error")
  }
  # nor does the zero SD of another block
  d$data$row <- seq_along(d$y)
  two <- list(id = ~ diag(0 + b + c | id), row = ~ 1 | row)
  expect_warning(declare(two, zero, positive, row = random_block(sd = zero)), class = "RoBMA_redundant_warning")
  expect_error(declare(two, zero, zero, row = random_block(sd = zero)), "zero-heterogeneity", class = "RoBMA_input_error")
})

test_that("a null hypothesis with an improper posterior is refused", {
  d <- .arm_contrasts()
  expect_warning(fit <- brma.mv(yi = d$y[1:5], V = d$V[1:5, 1:5], data = d$data[1:5, ], random = ~ 1 | id, measure = "GEN", prior_unit_information_sd = 1,
                                prior_effect = prior("normal", list(0, .5)), prior_heterogeneity = prior("normal", list(0, .5), list(0, Inf)),
                                sample = 500, burnin = 500, adapt = 200, chains = 1, seed = 1, convergence_checks = NULL, silent = TRUE), class = "RoBMA_redundant_warning")
  for (method in c("qCMDE", "KDE")) {
    expect_error(hypothesis(fit, "mu = 0", density_method = method), "null hypothesis is improper", class = "RoBMA_input_error")
    expect_no_error(suppressWarnings(hypothesis(fit, "mu = .1", density_method = method)))
  }
  expect_no_error(suppressWarnings(hypothesis(fit, "mu > 0")))
  expect_warning(PET <- bPET.mv(yi = d$y, V = d$V * rep(c(1, 2), each = 3), data = d$data, random = ~ 1 | id, measure = "GEN", prior_unit_information_sd = 1,
                                prior_effect = prior("normal", list(0, .5)), prior_heterogeneity = prior("normal", list(0, .5), list(0, Inf)),
                                sample = 500, burnin = 500, adapt = 200, chains = 1, seed = 1, convergence_checks = NULL, silent = TRUE), class = "RoBMA_redundant_warning")
  expect_error(hypothesis(PET, "PET = 0", density_method = "KDE"), "null hypothesis is improper", class = "RoBMA_input_error")
  expect_no_error(suppressWarnings(hypothesis(PET, "PET = .5", density_method = "KDE")))
})

test_that("the Jeffreys prior of the heterogeneity agrees with numerical integration for a singular covariance", {
  d <- .arm_contrasts()
  y <- d$y + c(0, 0, .3, 0, 0, 0)
  expect_warning(fit <- brma.mv(yi = y, V = d$V, data = d$data, random = ~ 1 | id, measure = "GEN", prior_unit_information_sd = 1,
                                prior_effect = prior_jeffreys("location"), prior_heterogeneity = prior_jeffreys("scale"),
                                sample = 6000, burnin = 1000, adapt = 1000, chains = 2, seed = 1, convergence_checks = NULL, silent = TRUE), class = "RoBMA_redundant_warning")
  u <- seq(log(1e-3), log(300), length.out = 400)
  value <- vapply(exp(u), function(tau) {
    W <- solve(d$V + tau^2 * diag(6))
    e <- eigen(d$V, symmetric = TRUE, only.values = TRUE)$values
    mu <- sum(W %*% y) / sum(W)
    .5 * determinant(W)$modulus[1L] - .5 * log(sum(W)) - .5 * drop(crossprod(y - mu, W %*% (y - mu))) - 5 / 2 * log(2 * pi) +
      .5 * log(mean((tau^2 / (pmax(e, 0) + tau^2))^2))
  }, 0)
  p <- exp(value - max(value))
  draws <- log(.analysis(fit)$draws[, "tau"])
  error <- stats::sd(draws) / sqrt(posterior::ess_mean(matrix(draws, ncol = 2)))
  expect_lt(abs(mean(draws) - sum(p * u) / sum(p)), 4 * error + .005)
  expect_lt(abs(as.numeric(logml(add_marglik(fit))) - max(value) - log(sum(p) * diff(u)[1L])), .03)
})

test_that("the normal approximation warns at a limit of the parameter", {
  fit <- suppressWarnings(brma(yi = c(.1, .3, .2, .5), sei = c(.1, .2, .15, .2), cluster = c(1, 1, 2, 2), measure = "GEN",
                               prior_unit_information_sd = 1, sample = 200, burnin = 100, adapt = 100, chains = 1, seed = 1, silent = TRUE))
  printed <- function(null, method) paste(capture.output(print(suppressWarnings(hypothesis(fit, null, density_method = method)))), collapse = " ")
  expect_match(printed("rho = 0", "normal"), "limit of the parameter")
  expect_no_match(printed("rho = .5", "normal"), "limit of the parameter")
  expect_no_match(printed("rho = 0", "KDE"), "limit of the parameter")
})
