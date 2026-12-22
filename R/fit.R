#' Fit one ordered count series
#'
#' @param counts Motif-by-window matrix with columns named 1 through T in order.
#' @param motif One row name.
#' @param chains,iter,warmup Number of chains, total iterations per chain and warmup iterations.
#' @param seed Stan seed.
#' @param priors Named overrides for a_mu, b_mu, log_K_mean, log_K_sd, alpha_P or alpha_delta.
#' @param model Optional compiled Stan model from a previous result.
#' @return A list with fit, states, parameters, input and model.
#' @export
fit_bnb <- function(counts,motif,chains=4L,iter=4000L,warmup=iter %/% 2,
                    seed=123,priors=list(),model=NULL) {
  check_counts(counts)
  if (!identical(colnames(counts),as.character(seq_len(ncol(counts)))))
    stop("Expected contiguous window labels 1 to T in order.")
  if (!is.character(motif) || length(motif)!=1 || !motif %in% rownames(counts))
    stop("Select one motif by name.")
  y <- as.integer(counts[motif,])
  d <- data.frame(motif=motif,window=seq_along(y),y=y)
  if (!requireNamespace("rstan",quietly=TRUE)) stop("Install rstan for fitting.")
  if (length(unique(y)) < 3) stop("Too little variation to support three states.")
  # Illustrative defaults only. Gamma uses shape and rate.
  defaults <- list(a_mu=2,b_mu=2/mean(y),log_K_mean=log(1/25),
                   log_K_sd=1,alpha_P=matrix(1,3,3),alpha_delta=rep(1,3))
  stopifnot(all(names(priors) %in% names(defaults)))
  input <- c(list(N=nrow(d),y=y),utils::modifyList(defaults,priors))
  if (is.null(model)) model <- rstan::stan_model(system.file("stan","bnb_hmm.stan",package="TrAMLine"))
  init <- function() list(mu=as.numeric(stats::quantile(y,c(.15,.5,.85)))+c(.1,.2,.3),
                          log_K=stats::rnorm(3,input$log_K_mean,.15))
  fit <- rstan::sampling(model,data=input,init=init,chains=chains,iter=iter,
                         warmup=warmup,seed=seed,cores=1,
                         control=list(adapt_delta=.95,max_treedepth=12))
  pars <- c("mu","theta","P","delta")
  estimates <- rstan::summary(fit,pars=pars)$summary
  p <- t(apply(rstan::extract(fit,pars="prob")$prob,c(2,3),mean))
  stopifnot(all(is.finite(p)),max(abs(rowSums(p)-1))<1e-6)
  colnames(p) <- c("low","intermediate","high")
  states <- data.frame(d,p,state=colnames(p)[max.col(p,ties.method="first")])
  list(fit=fit,states=states,parameters=estimates,input=input,model=model)
}
