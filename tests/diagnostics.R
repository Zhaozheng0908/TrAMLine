library(TrAMLine)
ri <- getFromNamespace("rand_index","TrAMLine")
waic <- getFromNamespace("window_waic","TrAMLine")
stopifnot(ri(c(1,1,2),c("b","b","a"))==1,
          abs(ri(c(1,1,2),c(1,2,2))-1/3)<1e-10,is.na(ri(1:3,NULL)))
d <- list(mu=matrix(1:6,2),theta=matrix(3,2,3),
          delta=rbind(c(.2,.3,.5),c(.5,.3,.2)),
          P=array(rep(c(.5,.2,.1,.3,.3,.2,.2,.5,.7),each=2),c(2,3,3)))
ll <- t(sapply(1:2,function(i) {
  a <- d$delta[i,]*dnbinom(2,size=3,mu=d$mu[i,])
  joint <- sum((a %*% d$P[i,,])*dnbinom(4,size=3,mu=d$mu[i,]))
  log(c(sum(a),joint/sum(a)))
}))
expected <- -2*sum(log(colMeans(exp(ll)))-apply(ll,2,var))
stopifnot(abs(waic(c(2,4),d)-expected)<1e-9)
