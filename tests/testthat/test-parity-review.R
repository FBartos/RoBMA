test_that("best selection resolves sharp transitions for two correlated pairs", {
  r <- .95
  mu <- .24095
  d <- data.frame(y = c(.12,.2,.08,.04), publication = rep(1,4))
  pair <- c(1,1,2,2)
  V <- .04*((1-r)*diag(4) + r*outer(pair,pair,"=="))
  cutoff <- qnorm(.975) - mu/.2
  misses <- integrate(function(x) dnorm(x) * pnorm((cutoff-sqrt(r)*x)/sqrt(1-r))^2,
                      -10, 10, rel.tol=1e-10)$value
  expected <- 1 - .9 * misses^2
  for (tolerance in c(.005,.00005)) {
    f <- bselmodel.mv(y, V, data=d, measure="SMD", effect_direction="positive",
      prior_effect=prior("point", list(mu)), selection_control=set_selection_likelihood_control(relative_tolerance=tolerance),
      prior_bias=prior_weightfunction(steps=.025,weights=wf_fixed(c(1,.1)),
        model=selection_model(weight_rule="best", group=publication)),
      chains=1L, sample=4L, burnin=0L, adapt=0L, seed=10L, silent=TRUE, convergence_checks=NULL)
    a <- .analysis(f)
    gaussian <- -.5*(4*log(2*pi) + log(det(V)) + sum((d$y-mu)*solve(V,d$y-mu)))
    observed <- exp(gaussian + log(.1) - .joint_log_lik(a,a$draws))
    expect_lt(max(abs(observed - expected)), 1e-5)
  }
})

test_that("estimate deletion retains other errors even when the selection tilt cancels", {
  d <- data.frame(y=c(.19,-.12),obs=1:2)
  V <- matrix(c(.04,.018,.018,.09),2)
  for (mode in c("condition","integrate")) {
    w <- if (mode == "condition") .25 else 1
    spec <- selection_model(estimate_random_effects=mode,known_sampling_variance="condition")
    f <- bselmodel.mv(y,V,data=d,random=~1|obs, measure="SMD",effect_direction="positive",
      prior_heterogeneity=prior("point",list(.25)),prior_effect=prior("point",list(0)),
      prior_bias=prior_weightfunction(steps=.5, weights=wf_fixed(c(1,w)),model=spec),
      chains=1L,sample=20L,burnin=10L,adapt=0L,seed=23L,silent=TRUE,convergence_checks=NULL)
    a <- .analysis(f)
    if (mode=="condition") {
      retained <- d$y[2] - .25*a$draws[,"context1[2]"]
      shift <- .25*a$draws[,"context1[1]"]
    } else {
      e <- a$draws[,paste0("samplingContext[",1:2,"]")] %*% chol(V)
      u <- .25*a$draws[,paste0("samplingContext[",3:4,"]")]
      retained <- (e+(matrix(d$y,20,2,byrow=TRUE)-e-u)%*%solve(V+diag(.25^2,2))%*%V)[,2]
      shift <- 0
    }
    truth <- dnorm(d$y[1], shift+.018/.09*retained, sqrt(.04-.018^2/.09+.25^2*(mode=="integrate")), log=TRUE)
    expect_lt(max(abs(log_lik(f)[,1]-truth)),1e-5)
  }
})

test_that("a named nested allocation has one owner for every gate", {
  d <- data.frame(y=c(.21,-.19,.25,.06,-.12,.15), x=1:6, study=rep(1:3,each=2), site=rep(1:2,3),obs=1:6)
  V <- diag(.04,6)
  h <- BMA.mv(y,V,data=d,measure="SMD",random=list(nested=~1|study/obs,site=~1|site),
    prior_heterogeneity=prior("point",list(.25)),sample=80,chains=1,burnin=50,adapt=500,seed=35,silent=TRUE,convergence_checks=NULL)
  z <- as_draws_matrix(h)
  expect_true("tau(nested)_indicator" %in% colnames(z))
  expect_false(any(grepl("tau[(]nested_.*[)]_indicator",colnames(z))))
  expect_setequal(rownames(summary(h)$inclusion_random),c("nested","site"))
  expect_equal(sum(grepl("tau[(]nested[)] [(]inclusion[)]",names(coef(h)))),1L)
  expect_true(all(as.numeric(pooled_heterogeneity(h, component="nested"))[z[,"tau(nested)_indicator"]==0] == 0))
  fit <- brma.mv(y,V,data=d,measure="SMD",random=list(study=~1+x|study),scale=list(study=~x),
    prior_heterogeneity=prior("point",list(.2)),sample=100L,chains=1L,burnin=50,adapt=1000,seed=10,
    silent=TRUE,convergence_checks=NULL)
  expect_true(length(coef(fit))>1)
  expect_true(nrow(summary(fit)$estimates_random)>0)
})

test_that("a declared inclusion acts on its assigned share", {
  d <- data.frame(y=c(.21,-.19,.25,.06,-.12,.15), study=rep(1:3,each=2L), obs=1:6)
  V <- diag(.04,6L)
  point <- function(x) prior("point", list(x))
  for (action in c("remove", "redistribute")) {
    law <- prior_random(allocation=random_variance_allocation(name="split",terms=c("study","obs"),
      sd=point(.3), inclusion=list(study=point(.5)), gate_action=action))
    f <- brma.mv(y,V,data=d,measure="SMD",random=list(study=~1|study,obs=~1|obs),
      prior_heterogeneity=law,sample=150,adapt=1000,burnin=100,chains=1,
      convergence_checks=NULL,seed=35,silent=TRUE)
    a <- .analysis(f)
    gate <- a$events[, "allocationGate1"]
    expect_true(any(gate) && any(!gate))
    shares <- .mv_shares(a,a$draws)
    expected <- cbind(a$draws[,"allocation1share1"] * gate, 1-a$draws[,"allocation1share1"])
    if (action == "redistribute") expected <- expected / rowSums(expected)
    expect_equal(shares, expected, ignore_attr=TRUE)
    expect_equal(as.numeric(pooled_heterogeneity(f, component="total")), .3 * sqrt(rowSums(expected)))
  }
})

test_that("explicit independent SDs are repeated on random coefficient axes", {
  d <- data.frame(y=c(.21,-.19,.25,.06,-.12,.15), group=rep(1:2,each=3),visit=factor(rep(1:3,2)))
  f <- brma.mv(y,diag(.04,6),mods=~0+visit, random=~diag(0+visit|group), data=d,measure="SMD",
    set_contrast_factor_predictors="independent",prior_heterogeneity=prior_random(sd=prior("point",list(.3))),
    sample=15L,chains=1L,adapt=0L,burnin=0L,seed=34L,silent=TRUE,convergence_checks=NULL)
  a <- .analysis(f)
  expect_equal(.latent_cov(a,1L),diag(.09,6),tolerance=1e-5)
  expect_false(any(startsWith(names(a$priors),"share")))
  expect_true(all(is.finite(log_lik(f))))
})
