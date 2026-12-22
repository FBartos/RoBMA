test_that("a paired probability has one midpoint, including fractional likelihood powers", {
  zero <- prior("point", list(0))
  for (power in c(1,.4,2)) {
    f <- brma.glmm(ai=c(1,2), ci=c(1,3), n1i=c(1,5), n2i=c(1,4),
      weights=rep(power,2), prior_effect=zero, prior_heterogeneity=zero,
      chains=1L, sample=10L, burnin=0L, adapt=0L, seed=12L, convergence_checks=NULL, silent=TRUE)
    exact <- power*c(0,lchoose(5,2)+lchoose(4,3)) + lbeta(1+power*c(2,5),1+power*c(0,4))
    expect_lt(max(abs(log_lik(f)[1,]-exact)),1e-5)
    if (power == 1) expect_equal(exp(log_lik(f)[1,1]),1/3,ignore_attr=TRUE,tolerance=1e-5)
  }
})

test_that("binomial and Poisson integrated scores agree with separate scalar quadrature", {
  settings <- list(chains=1L,sample=10L,burnin=0L,adapt=0L,seed=12L,convergence_checks=NULL,silent=TRUE)
  for (fn in c("OR","IRR")) {
   if (fn=="IRR") args <- list(x1i=c(1,8,183), x2i=c(6,7,201), t1i=c(12,120,5654),t2i=c(41,122,4931), prior_lograte=prior("normal",list(-2,1))) else args <- list(ai=c(1,8,183),ci=c(6,7,201),n1i=c(12,120,5654),n2i=c(41,122,4931),prior_baserate=prior("beta",list(.8,2)))
   f<-do.call(brma.glmm,c(args,list(prior_effect=prior("point",list(.5)),prior_heterogeneity=prior("point",list(.4)),measure=fn),settings))
   likelihood <- function(z,j){
    d <- .5+.4*z
    base <- if(fn=="OR") qlogis(args$ai[j]/args$n1i[j])-.25 else log(args$x1i[j]/args$t1i[j])-.25
    fun<-function(x){
    if(fn=="OR") dbinom(args$ai[j],args$n1i[j],plogis(x+d/2))*dbinom(args$ci[j],args$n2i[j],plogis(x-d/2))*dbeta(plogis(x),.8,2)*dlogis(x) else
    dpois(args$x1i[j],args$t1i[j]*exp(x+d/2))*dpois(args$x2i[j],args$t2i[j]*exp(x-d/2))*dnorm(x,-2,1)
    }
    integrate(fun,base-10,base+10,rel.tol=1e-9,abs.tol=1e-19)$value*dnorm(z)
   }
   expected<-sapply(1:3,function(j)log(integrate(function(z)vapply(z,likelihood,numeric(1),j=j),-9,9,rel.tol=1e-8,abs.tol=1e-15)$value))
   expect_lt(max(abs(log_lik(f)[1,]-expected)),1e-5)
  }
})

test_that("all-zero rates need an explicit law and the Niel-Weise corner retains the normalizer", {
  expect_error(brma.glmm(x1i=0,x2i=0,t1i=20,t2i=30,measure="IRR"),"prior_lograte")
  data("dat.nielweise2008", package="metadat", envir=environment())
  d <- get("dat.nielweise2008")
  phi <- log(sum(d$x1i + d$x2i)) - log(sum(d$t1i + d$t2i))
  mu <- -.730154817085774
  tau <- .0274931183707227
  fit <- brma.glmm(x1i=7,x2i=11,t1i=1344,t2i=1988,measure="IRR",
    prior_lograte=prior("normal",list(phi,1)),prior_effect=prior("point",list(mu)),
    prior_heterogeneity=prior("point",list(tau)), sample=4L, chains=1L, burnin=0L,adapt=0L,
    seed=2L, silent=TRUE, convergence_checks=NULL)
  # Independently integrated in the log-rate and standard Normal deviation.
  expect_lt(max(abs(log_lik(fit) + 6.5891623472519)),1e-5)
})

test_that("selection of one correlated row uses the other observations", {
  V <- matrix(c(.04,.012,0,.012,.09,0,0,0,.16),3)
  d <- data.frame(y=c(.25,-.32,.08), g=c(1L,1L,2L))
  fit <- brma.mv(yi=y, V=V, random=~1|g, data=d, measure="SMD",
    prior_heterogeneity=prior("point",list(.2)), prior_effect=prior("point",list(.1)),
    chains=1L, sample=5L, burnin=0L, adapt=0L, silent=TRUE, seed=12L, convergence_checks=NULL)
  M <- V + .2^2 * outer(d$g,d$g,"==")
  r <- d$y - .1
  log_density <- function(i) {
    L <- chol(M[i,i,drop=FALSE])
    sum(dnorm(forwardsolve(t(L),r[i]),log=TRUE) - log(diag(L)))
  }
  score <- vapply(1:3, function(i) log_density(1:3)-log_density((1:3)[-i]), 0)
  expect_equal(unname(as.numeric(log_lik(fit)[1,])), score, tolerance=1e-5)
  a <- .analysis(fit)
  expect_equal(.joint_log_lik(a,a$draws[1,,drop=FALSE]),log_density(1:3),tolerance=1e-5)
  expect_gt(abs(sum(score)-log_density(1:3)),.01)
})

test_that("likelihood powers remain inside the shared Gaussian integral", {
  d <- data.frame(y=c(.31,-.27,.1),se=c(.17,.18,.21),w=c(1.7,.3,2),x=1:3,id=c(1,1,2))
  f <- brma(yi=y,sei=se,weights=w,cluster=id,scale=~x,data=d,measure="SMD",
    prior_effect=prior("point",list(.2)),prior_scale=prior("point",list(.4)),
    prior_heterogeneity=prior("point",list(.3)),prior_heterogeneity_allocation=prior("point",list(.6)),
    chains=1L,sample=10L,burnin=0L,adapt=0L,silent=TRUE,seed=1L,convergence_checks=NULL)
  tau <- .3*exp(.4*(d$x-2))
  expect_equal(as.numeric(predict(f,type="terms.scale")[1,]),tau)
  logpart <- function(i) log(integrate(function(g) vapply(g, function(z) {
    dnorm(z)*prod(dnorm(d$y[i],.2+tau[i]*sqrt(.6)*z,sqrt(d$se[i]^2+.4*tau[i]^2))^d$w[i])
  },numeric(1)), -Inf,Inf,rel.tol=1e-9)$value)
  score <- c(logpart(1:2)-logpart(2), logpart(1:2)-logpart(1), logpart(3))
  expect_equal(as.numeric(log_lik(f)[1,]), score, tolerance=1e-5)
  expect_equal(as.numeric(log_lik(f,unit="cluster")[1,]), c(logpart(1:2),logpart(3)), tolerance=1e-5)
})
