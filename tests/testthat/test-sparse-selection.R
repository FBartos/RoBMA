test_that("sparse simplex evidence retains a finite chart when a cumulative weight rounds to one", {
  f <- bselmodel(yi=c(.12,.2,-.1,.4,.45,.01,.05,.22),sei=rep(c(.15,.16),4),measure="SMD",
    prior_bias=prior_weightfunction("one-sided",c(.025,.05,.1,.5),wf_cumulative(rep(.1,5))),
    effect_direction="positive",prior_effect=prior("normal",list(0,.35)),
    prior_heterogeneity=prior("normal",list(0,.2),list(0,Inf)),
    sample=1200L,chains=2,adapt=400,burnin=100,seed=822,silent=TRUE,convergence_checks=NULL)
  a <- f$analysis
  plan <- .bias_bridge_spec(a)
  z <- do.call(rbind,lapply(a$fit$execution$chains,function(x) as.matrix(x)[,plan$odds]))
  expect_true(all(is.finite(z)))
  expect_false(any(plan$odds %in% colnames(as_draws_matrix(f))))
  implied <- t(apply(stats::plogis(z),1,cumprod))
  expect_equal(unname(implied), unname(a$draws[,plan$local[-1L]]), tolerance=1e-8)
  for (method in c("normal","warp3")) {
    solved <- bridge_sampler(add_marglik(f,method=method))
    expect_true(all(solved$converged))
    expect_true(all(is.finite(solved$mcse_logml)))
  }
})

test_that("single sparse selection weight agrees with an independent beta integral", {
  y <- c(.12,.2,-.1,.4)
  se <- rep(.15,4)
  f <- bselmodel(yi=y,sei=se,measure="SMD",effect_direction="positive",
    prior_bias=prior_weightfunction("one-sided",.025,wf_cumulative(c(.15,.25))),
    prior_effect=prior("point",list(.05)), prior_heterogeneity=prior("point",list(0)),
    sample=3000L,chains=2L,adapt=500L,burnin=200L,seed=319L,silent=TRUE,convergence_checks=NULL)
  likelihood <- function(u) {
    w <- qbeta(u,.25,.15)
    p <- pnorm(qnorm(.975),.05/.15,lower.tail=FALSE)
    prod(dnorm(y,.05,.15)) * w^sum(y/se<qnorm(.975)) / (p + w*(1-p))^length(y)
  }
  exact <- log(integrate(likelihood,0,1,rel.tol=1e-9)$value)
  for (method in c("normal","warp3")) {
    result <- bridge_sampler(add_marglik(f,method=method))
    expect_lt(abs(result$logml-exact), 5*result$mcse_logml + .005)
  }
})
