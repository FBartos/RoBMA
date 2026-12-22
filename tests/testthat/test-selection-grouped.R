test_that("JAGS and replay evaluate the normalized distribution of a correlated pair", {
  y <- c(.21, -.16)
  V <- matrix(c(.04,.018,.018,.09), 2)
  r <- .018 / sqrt(.04*.09)
  quadrant <- .25 + asin(r)/(2*pi)
  q <- .25
  x <- drop(crossprod(y, solve(V, y)))
  base <- -log(2*pi) - .5*(log(det(V)) + x)
  for (rule in c("product", "best")) {
    model <- selection_model(weight_rule = rule, group = publication)
    mechanism <- prior_weightfunction(steps = .5, weights = wf_fixed(c(1,q)), model = model)
    fit <- bselmodel.mv(y, V, prior_bias = mechanism, data = data.frame(publication = c("A","A")),
      measure = "SMD", effect_direction = "positive", prior_effect = prior("point", list(0)),
      chains = 1L, sample = 4L, burnin = 0L, adapt = 0L, seed = 41L, silent = TRUE, convergence_checks = NULL)
    a <- .analysis(fit)
    norm <- if (rule == "product") quadrant * (1 + q^2) + (1 - 2*quadrant)*q else 1 - (1-q)*quadrant
    expected <- base - log(norm) + if (rule == "product") log(q) else 0
    expect_lt(max(abs(.joint_log_lik(a, a$draws) - expected)), 1e-5)
    expect_equal(a$fit$execution$modules[["RoBMA"]], as.character(packageVersion("RoBMA")))
    expect_true(grepl("drmselected", a$model$program))
    schur <- function(j) {
      other <- 3-j
      center <- V[j,other] * y[other]/V[other,other]
      sd <- sqrt(V[j,j] * (1-r^2))
      w <- if (rule == "best" && y[other] > 0) 1 else q
      dnorm(y[j], center, sd, log=TRUE) + log(if (y[j] > 0) 1 else w) -
        log(w + (1-w)*pnorm(center/sd))
    }
    expect_equal(as.numeric(log_lik(fit)[1, ]), vapply(1:2, schur, 0), tolerance=1e-5)
  }
})

test_that("best selection partitions and retained error roles are explicit", {
  d <- data.frame(y = c(.23,-.15,.42), g = c("A","A","B"))
  V <- diag(.04,3) + .01
  expect_error(bselmodel.mv(y,V,data=d,measure="SMD",selection=selection_model(weight_rule="best",group=g),
                            only_priors=TRUE), "different publication")
  expect_error(bselmodel.mv(y,V,data=d,measure="SMD",selection=selection_model(weight_rule="best",group=absent),
                            only_priors=TRUE), "grouping column")
  fit <- bselmodel.mv(y,V,data=d, measure="SMD",selection=selection_model(group=unused,
    known_sampling_variance="condition"), prior_effect=prior("point",list(.2)),
    chains=1L,sample=8L,adapt=0L,burnin=0L,silent=TRUE,seed=8L,convergence_checks=NULL)
  a <- .analysis(fit)
  q <- solve(V)
  resid <- drop(q %*% (d$y - .2))
  truth <- dnorm(resid / diag(q), sd = sqrt(1/diag(q)), log=TRUE)
  expect_equal(as.numeric(log_lik(fit)[1,]), truth, tolerance = 1e-5)
  expect_lt(diff(range(.joint_log_lik(a,a$draws))), 1e-5)
})

test_that("a nested sampling covariance integrates one shared and two child factors", {
  n <- 6L
  group <- rep(1:2, each=3)
  V <- .4 + .25 * outer(group, group, "==") + .35 * diag(n)
  mu <- c(.2,-.1,.1,.4,.1,-.3)
  p <- list(mu, as.numeric(V), rep(1,n), .25, c(1,.2), c(1,2), rep(1,n), c(1,0,512,8192,8,.005,1), 0)
  block <- function(x, idx) {
    inner <- function(u) {
      loc <- mu[idx] + sqrt(.4)*x + .5*u
      dnorm(u)*prod(.2 + .8*pnorm((loc-.25)/sqrt(.35)))
    }
    integrate(Vectorize(inner),-9,9,rel.tol=1e-8)$value
  }
  integrand <- function(x) dnorm(x)*block(x,1:3)*block(x,4:6)
  expected <- integrate(Vectorize(integrand),-9,9,rel.tol=1e-7)$value
  expect_equal(.selection_native(mu,p), log(expected), tolerance=1e-5)
})

test_that("independent block names and shared nested switches survive compilation", {
  d <- data.frame(y=seq(-.25,.25,length.out=12),x=1:12,study=rep(1:3,each=4),
                  district=rep(1:4,3),id=1:12)
  f <- BMA.mv(y, rep(.04,12), data=d, random=list(~1|study/id,~1|district),
    measure="SMD", sample=150L, burnin=100L,adapt=1000L,chains=1L, seed=18L, silent=TRUE,
    convergence_checks=NULL)
  a <- .analysis(f)
  expect_identical(unname(a$mv$switches), c("randomGate1","randomGate1","randomGate2"))
  shares <- .mv_shares(a,a$draws)
  expect_equal(rowSums(shares[,1:2]) > 0, unname(a$events[,"randomGate1"]))
  expect_true(all(rowSums(shares) <= 1 + 1e-12))
  expect_true(all(is.finite(log_lik(f))))
  expect_false(any(grepl("randomGate", names(coef(f)))))
})
