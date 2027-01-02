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
  expect_setequal(rownames(summary(h)$inclusion_components),
                  c("Effect", "Heterogeneity: nested", "Heterogeneity: site"))
  expect_equal(sum(grepl("tau[(]nested[)] [(]inclusion[)]",names(coef(h)))),1L)
  expect_true(all(as.numeric(pooled_heterogeneity(h, component="nested"))[z[,"tau(nested)_indicator"]==0] == 0))
  fit <- brma.mv(y,V,data=d,measure="SMD",random=list(study=~1+x|study),scale=list(study=~x),
    prior_heterogeneity=prior("point",list(.2)),sample=100L,chains=1L,burnin=50,adapt=1000,seed=10,
    silent=TRUE,convergence_checks=NULL)
  expect_true(length(coef(fit))>1)
  expect_true(all(c("tau_common", "tau(intercept)", "tau(x)") %in% colnames(as_draws_matrix(fit, include_auxiliary = TRUE))))
  expect_true("mu" %in% rownames(summary(fit)$estimates))
})

test_that("a declared inclusion acts on its assigned share", {
  d <- data.frame(y=c(.21,-.19,.25,.06,-.12,.15), study=rep(1:3,each=2L), obs=1:6)
  V <- diag(.04,6L)
  point <- function(x) prior("point", list(x))
  for (action in c("remove", "redistribute")) {
    law <- prior_random(allocation=random_variance_allocation(name="split",terms=c("study","obs"),
      sd=point(.3), inclusion=list(study=point(.5)), gate_action=action))
    if (action == "redistribute") {
      expect_error(brma.mv(y,V,data=d,measure="SMD",random=list(study=~1|study,obs=~1|obs),
        prior_heterogeneity=law,only_priors=TRUE),class="RoBMA_prior_gate_action")
      next
    }
    f <- brma.mv(y,V,data=d,measure="SMD",random=list(study=~1|study,obs=~1|obs),
      prior_heterogeneity=law,sample=150,adapt=1000,burnin=100,chains=1,
      convergence_checks=NULL,seed=35,silent=TRUE)
    a <- .analysis(f)
    gate <- a$events[, "allocationGate1"]
    expect_true(any(gate) && any(!gate))
    shares <- .mv_shares(a,a$draws)
    expected <- cbind(a$draws[,"allocation1share1"] * gate, 1-a$draws[,"allocation1share1"])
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

test_that("a nondefault component prior keeps its weight and its own model axis", {
  d <- data.frame(lab=rep(1:3,each=4),study=rep(1:6,each=2),z=rep(c(-.5,.5),6),
                  tau_mod=1:12,y=seq(-.2,.6,length.out=12))
  fit <- BMA.mv(y,diag(.04,12),data=d,measure="SMD",mods=~tau_mod,
    random=list(~1|lab,~1|study),scale=list(lab=~z,study=~1),
    prior_scale=list(lab=list(intercept=prior("normal",list(0,.5),list(0,Inf),prior_weights=5)),
                     study=list()),
    prior_heterogeneity_null=prior("point",list(0)),
    chains=1,sample=60,burnin=50,adapt=500,seed=211,silent=TRUE,convergence_checks=NULL)
  expect_equal(.analysis(fit)$priors$tau_lab$weight,5)
  expect_true("tau_mod" %in% rownames(summary(fit)$inclusion_mods))
  labels <- names(summary_models(fit)$marginal)
  expect_true("Random: lab" %in% labels)
  expect_false(any(startsWith(labels,"Location: scale:")))
  expect_s3_class(summary_models(fit,type="individual")$individual,"bt_table")
  expect_s3_class(as.data.frame(summary_models(fit,type="individual")$individual),"data.frame")
})

test_that("large products and nested transitions retain their logarithmic mass", {
  log_mass <- function(mu,se,cov,w) {
    n <- length(se)
    args <- list(rep(mu,n),as.numeric(cov),se,qnorm(.975),c(1,w),c(1,2),rep(2,n),
                 c(1,0,512,8192,8,.005,1),0)
    .selection_native(rep(-1,n),args,TRUE)
  }
  expect_lt(abs(log_mass(-1,rep(.2,160),diag(.01,160),.005)-160*log(.005)),1e-5)
  group <- rep(1:2,each=3)
  S <- .05 + .05*outer(group,group,"==") + .005*diag(6)
  # Integrate each lab conditional on the common factor. Independent lab
  # probabilities multiply before integrating over the common factor.
  lab <- function(x) integrate(function(t) {
    p <- pnorm((sqrt(.05)*(x+t)-.2*qnorm(.975))/sqrt(.005))
    dnorm(t)*(.01+.99*p)^3
  }, -12,12,rel.tol=1e-9,abs.tol=1e-13)$value
  ref <- log(integrate(function(x) dnorm(x)*vapply(x,lab,0)^2, -12,12,rel.tol=1e-8)$value)
  expect_lt(abs(log_mass(0,rep(.2,6),S,.01)-ref),1e-5)
})

test_that("a row source is bound only to its declared predictor", {
  d <- data.frame(y=1:6/20,z=1:6,lab=rep(1:3,each=2),study=1:6)
  block <- function(key) random_block(sd_source=random_sd_source(key,shape="row",positive=TRUE))
  fit <- function(id) brma.mv(y,diag(.04,6),measure="SMD",data=d,random=list(~1|lab,~1|study),
    scale=list(lab=~z,study=~1),prior_heterogeneity=prior_random(lab=block(id)),
    chains=1,sample=30,burnin=20,adapt=500,seed=10,silent=TRUE,convergence_checks=NULL)
  expect_error(fit("tau_study"),class="RoBMA_prior_scale_source_target")
  f <- fit("tau_lab")
  expect_true(all(is.finite(log_lik(f))))
  expect_identical(.analysis(f)$mv$sources$lab$source,"tau_lab")
})

test_that("a coefficient split uses its declared parent and variance convention", {
  d <- data.frame(y=1:6/20,x=c(-1,0,1,-1,0,1),study=rep(1:2,each=3),drug=rep(1:3,2))
  fit <- function(scale,child="study") {
    law <- prior_random(
      root=random_variance_allocation("root",terms=c(study="study",drug="drug"),sd=prior("point",list(.3))),
      split=random_variance_allocation("split",terms="study",target="sd_component",scale=scale,
                                       parent=allocation_ref("root",child)))
    brma.mv(y,diag(.04,6),random=list(~diag(1+x|study),~1|drug),measure="SMD",data=d,
      prior_heterogeneity=law,chains=1,sample=30,burnin=20,adapt=500,seed=10,
      silent=TRUE,convergence_checks=NULL)
  }
  expect_error(fit("total_variance","drug"),class="RoBMA_input_error")
  for (scale in c("total_variance","mean_variance")) {
    a <- .analysis(fit(scale))
    x <- .random_quantities(a,standardized=TRUE)
    k <- if (scale=="total_variance") 1 else 2
    expect_equal(x[,"study: tau2(intercept)"] + x[,"study: tau2(x)"], k*x[,"tau2(study)"])
    expect_equal(x[,"study: tau2_prop(intercept)"]+x[,"study: tau2_prop(x)"],rep(1,30))
    Z <- a$mv$components[[1]]$Z
    S <- Z %*% diag(x[1,c("study: tau2(intercept)","study: tau2(x)")]) %*% t(Z)
    ref <- S*outer(d$study,d$study,"==") + x[1,"tau2(drug)"]*outer(d$drug,d$drug,"==")
    expect_equal(.latent_cov(a,1),ref,ignore_attr=TRUE,tolerance=1e-5)
  }
})

test_that("best selection integrates winning ranks directly in both tails", {
  pair <- rep(1:2,each=2)
  cut <- qnorm(.975)
  score <- function(mu,V,w) {
    args <- list(rep(mu,4),as.numeric(V),rep(.2,4),cut,c(1,w),c(1,2),rep(2,4),c(1,1,512,8192,8,.005,1),0)
    .selection_native(rep(0,4),args)
  }
  r <- .3
  V <- .04*((1-r)*diag(4)+r*outer(pair,pair,"=="))
  mu <- -1.2
  hit <- integrate(function(x) {
    log_miss <- pnorm((cut-mu/.2-sqrt(r)*x)/sqrt(1-r),log.p=TRUE)
    dnorm(x)*(-expm1(2*log_miss))
  }, -14,14,abs.tol=1e-35,rel.tol=1e-10)$value
  expect_lt(abs(score(mu,V,0)-log(2*hit-hit^2)),1e-5)
  V <- .04*(.93+.05*outer(pair,pair,"==")+.02*diag(4))
  x <- seq(-10,10,.05)
  weight <- .05*dnorm(x)
  miss <- pnorm((cut-.5-outer(sqrt(.93)*x,sqrt(.05)*x,"+"))/sqrt(.02))
  joint <- sum(weight*(miss^2 %*% weight)^2)
  expect_lt(abs(score(.1,V,.2)-log1p(-.8*joint)),1e-5)
})

test_that("dense correlated selection respects a small-probability bound", {
  n <- 160
  rho <- .1
  V <- .01*toeplitz(rho^(0:(n-1)))
  w <- .005
  args <- list(rep(-.5,n),as.numeric(V),rep(.1,n),qnorm(.975),c(1,w),
               c(1,2),rep(2,n),c(1,0,512,8192,8,.005,1),0)
  # A k-way simultaneous threshold crossing implies a crossing by the
  # sum. The AR(1) row sum bounds its variance even for nonadjacent rows.
  k <- seq_len(n)
  z <- qnorm(.975)+5
  lp <- pnorm(-sqrt(k*(1-rho)/(1+rho))*z,log.p=TRUE)
  lp[1] <- pnorm(-z,log.p=TRUE)
  margin <- log1p(sum(exp(lchoose(n,k)+k*log(1/w-1)+lp)))
  expect_lt(margin,1e-5)
  expect_lt(abs(.selection_native(rep(0,n),args)-n*log(w)),1e-5)
})

test_that("dense selection normalizers match sequential integration", {
  # Autoregressive estimates are a Markov chain, so the normalizer is a sequence
  # of one-dimensional integrals.
  rule <- eigen(outer(1:40, 1:40, function(i, j) ifelse(abs(i - j) == 1, pmin(i, j)/sqrt(4*pmin(i, j)^2 - 1), 0)))
  rule <- list(x = rule$values, w = 2*rule$vectors[1, ]^2)
  compare <- function(n, mean, rho, crit, weights, control = c(512, 65536, 8, .002)) {
    se <- seq(.1, .3, length.out = n)
    sd <- 1.2*se
    nodes <- lapply(se, function(se) {
      ends <- c(mean + 9*.36, sort(se*crit, decreasing = TRUE), mean - 9*.36)
      half <- -diff(ends)/2
      list(x = as.numeric(outer(rule$x, half) + rep(ends[-1] + half, each = 40)), w = as.numeric(outer(rule$w, half*weights/max(weights))))
    })
    value <- rep(1, length(nodes[[n]]$x))
    for (i in n:2) {
      center <- mean + rho*sd[i]/sd[i - 1]*(nodes[[i - 1]]$x - mean)
      value <- as.numeric(outer(center, nodes[[i]]$x, function(m, x) dnorm(x, m, sd[i]*sqrt(1 - rho^2))) %*% (nodes[[i]]$w*value))
    }
    exact <- log(sum(dnorm(nodes[[1]]$x, mean, sd[1])*nodes[[1]]$w*value)) + n*log(max(weights))
    args <- list(rep(mean, n), as.numeric(outer(sd, sd)*rho^abs(outer(1:n, 1:n, "-"))), se, crit, weights,
                 as.numeric(seq_along(weights)), rep(as.numeric(length(weights)), n), c(1, 0, control, 1), numeric(length(crit)))
    .selection_native(rep(0, n), args, normalizer = TRUE) - exact
  }
  for (n in c(6, 11)) {
    expect_lt(abs(compare(n, .2, .5, qnorm(.975), c(1, .3))), .003)
    expect_lt(abs(compare(n, .1, .7, qnorm(c(.975, .95, .5)), c(1, .6, .3, .05))), .003)
    # Weights that do not decrease, and two that are equal
    expect_lt(abs(compare(n, .3, .4, qnorm(c(.975, .95, .5)), c(.4, 1, 1, .7))), .003)
  }
  # A product of weights that no double can hold
  expect_lt(abs(compare(110, 0, .2, qnorm(.975), c(1, 1000))), .003)
  # Doubling the points continues the same sequence, also when their number is
  # no multiple of 64.
  for (points in c(50, 100, 130)) {
    expect_equal(compare(6, .2, .5, qnorm(.975), c(1, .3), c(points, 2*points, 8, 1e9)),
                 compare(6, .2, .5, qnorm(.975), c(1, .3), c(2*points, 2*points, 8, 1e9)), tolerance = 1e-10)
  }
})

test_that("nested conditional summaries intersect all declared ancestor switches", {
  d <- data.frame(y=c(.21,-.19,.25,.06,-.12,.15),a=rep(1:3,each=2),b=rep(1:2,3),c=1:6)
  point <- function(x) prior("point",list(x))
  top <- random_variance_allocation("top",terms=c("inner","c"),sd=point(.3),inclusion=list(inner=point(.5)))
  branch <- random_variance_allocation("inner",terms=c("a","b"),parent=allocation_ref("top","inner"),
                                        inclusion=list(a=point(.5)))
  f <- brma.mv(y,diag(.04,6),data=d,measure="SMD",random=list(a=~1|a,b=~1|b,c=~1|c),
    prior_heterogeneity=prior_random(top,branch),sample=180,adapt=500,burnin=100,chains=1,
    seed=11,silent=TRUE,convergence_checks=NULL)
  a <- .analysis(f)
  parent <- a$events[,"allocationGate1"]
  child <- a$events[,"allocationGate2"]
  expect_true(any(!parent & child) && any(parent & child))
  sizes <- .random_quantities(a)
  table <- summary(f,conditional=TRUE)$estimates_conditional
  shares <- colMeans(unclass(as_draws_matrix(f,conditional=TRUE,include_auxiliary=TRUE)),na.rm=TRUE)
  draws <- as_draws_matrix(f)
  expect_equal(mean(draws[parent & child,"tau(a)"]),mean(sizes[parent & child,"tau(a)"]))
  expect_equal(mean(draws[parent,"tau(b)"]),mean(sizes[parent,"tau(b)"]))
  expect_equal(table["tau(a)","Mean"],mean(sizes[parent & child,"tau(a)"]))
  expect_equal(table["tau(b)","Mean"],mean(sizes[parent,"tau(b)"]))
  expect_equal(shares[["tau2_prop(a)"]],mean(sizes[parent & child,"tau2_prop(a)"]))
  expect_equal(shares[["tau2_prop(b)"]],mean(sizes[parent,"tau2_prop(b)"]))
  expect_equal(as.numeric(pooled_heterogeneity(f,conditional=TRUE,component="a")),
               unname(sizes[parent & child,"tau(a)"]))
  expect_equal(unname(coef(f)["tau(a) (inclusion)"]),mean(child))
  expect_true(all(.heterogeneity_event(a)))
})

test_that("a disconnected product has additive log probability below machine range", {
  pair <- matrix(c(.04,.02,.02,.04),2)
  log_mass <- function(m) {
    V <- kronecker(diag(m),pair)
    n <- nrow(V)
    args <- list(rep(0,n),as.numeric(V),rep(.2,n),qnorm(.975),c(1,.005),
                 c(1,2),rep(1,n),c(1,0,512,8192,8,.005,1),0)
    .selection_native(rep(0,n),args)
  }
  expect_lt(abs(log_mass(150)-150*log_mass(1)),1e-5)
})

test_that("a beta inclusion law integrates over its declared interval", {
  d <- data.frame(y=1:6/20,a=rep(1:3,each=2),b=1:6)
  top <- random_variance_allocation("top",terms=c("a","b"),sd=prior("point",list(.3)),
    inclusion=list(b=prior("beta",list(2,1),list(.5,1))))
  f <- brma.mv(y,diag(.04,6),data=d,measure="SMD",random=list(a=~1|a,b=~1|b),
    prior_heterogeneity=prior_random(top),only_priors=TRUE)
  expect_equal(f$analysis$model$inclusion[["allocationGate1"]],7/9)
})

test_that("a moderator can own an allocation root without a second prior", {
  d <- data.frame(y=c(.10,.12,-.11,.03),group=c(1,1,2,2),obs=1:4,x=c(-1,1,-1,1))
  root <- random_variance_allocation("root",terms=c("group","obs"),
                                   sd_source=random_sd_source("mu_x",positive=TRUE))
  fit <- function(law) brma.mv(y,diag(.04,4),mods=~x,random=list(group=~1|group,obs=~1|obs),
    data=d,measure="SMD",prior_effect=prior("point",list(0)),prior_mods=list(x=law),
    standardize_continuous_predictors=FALSE,prior_heterogeneity=prior_random(root),
    sample=1500,chains=2,adapt=500,burnin=500,seed=12,silent=TRUE,convergence_checks=NULL)
  expect_error(fit(prior("normal",list(0,.1))),class="RoBMA_input_error")
  h <- fit(prior("gamma",list(3,10)))
  a <- .analysis(h)
  expect_identical(a$draws[,"tau"],a$draws[,"mu_x"])
  # Integrate the common slope and its conditional random variance split.
  # Each 2x2 covariance diagonalizes into the sum and difference axes.
  y <- d$y
  u <- (y[c(1,3)]+y[c(2,4)])/sqrt(2)
  v <- (y[c(2,4)]-y[c(1,3)])/sqrt(2)
  kernel <- function(t) {
    integrand <- function(p) {
      plus <- sqrt(.04+t^2*(1+p))
      minus <- sqrt(.04+t^2*(1-p))
      dnorm(u[1],0,plus)*dnorm(u[2],0,plus)*
        dnorm(v[1],sqrt(2)*t,minus)*dnorm(v[2],sqrt(2)*t,minus)
    }
    dgamma(t,3,10)*integrate(integrand,0,1,rel.tol=1e-8)$value
  }
  truth <- log(integrate(function(x) vapply(x,kernel,0),0,Inf,rel.tol=1e-7)$value)
  expect_lt(abs(logml(add_marglik(h))-truth),.06)
})

test_that("whitening also rotates the random covariance in every dependency block", {
  d <- data.frame(y=c(.2,.25,-.3,-.25,.04),study=c(1,1,2,2,3))
  V <- diag(c(.02,.07,.06,.03,.04))
  V[1,2] <- V[2,1] <- .01
  V[3,4] <- V[4,3] <- -.015
  f <- brma.mv(y,V,data=d,measure="SMD",random=~1|study,known_v_parameterization="whitened",
    prior_heterogeneity=prior("point",list(.25)),prior_effect=prior("normal",list(0,.5)),
    seed=17,chains=2,adapt=500,burnin=100,sample=3000,silent=TRUE,convergence_checks=NULL)
  P <- solve(V+.25^2*outer(d$study,d$study,"=="))
  variance <- 1/(sum(P)+1/.5^2)
  mu <- as.numeric(as_draws_matrix(f)[,"mu_intercept"])
  expect_lt(abs(mean(mu)-variance*sum(P %*% d$y)),5*sqrt(variance/coda::effectiveSize(mu)))
  expect_lt(abs(sd(mu)/sqrt(variance)-1),.065)
  expect_true(all(is.finite(log_lik(f))))
})
