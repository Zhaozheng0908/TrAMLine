rand_index <- function(labels, truth) {
  if (is.null(truth)) return(NA_real_)
  if (!is.atomic(truth) || !is.null(dim(truth)) || length(truth)!=length(labels) ||
      anyNA(truth) || length(labels)<2) stop("Supply one complete reference label per window.")
  tab <- table(labels, truth)
  pairs <- function(n) sum(choose(n,2))
  1-(pairs(rowSums(tab))+pairs(colSums(tab))-2*pairs(tab))/choose(length(labels),2)
}

# Each row is a posterior draw. Integrate out states before scoring a window.
window_waic <- function(y, draws) {
  q <- draws$delta
  if (nrow(q)<2) stop("WAIC requires at least two posterior draws.")
  score <- 0
  for (i in seq_along(y)) {
    if (i>1) {
      q <- q[,1]*draws$P[,1,] + q[,2]*draws$P[,2,] + q[,3]*draws$P[,3,]
    }
    a <- log(q) + stats::dnbinom(y[i],size=draws$theta,mu=draws$mu,log=TRUE)
    shift <- pmax(a[,1],a[,2],a[,3])
    mass <- exp(a-shift)
    total <- rowSums(mass)
    q <- mass/total
    ll <- shift+log(total)
    m <- max(ll)
    score <- score + m + log(mean(exp(ll-m))) - stats::var(ll)
  }
  -2*score
}

#' Inspect model fit, state recovery and chain mixing
#'
#' @param result Output from fit_bnb.
#' @param truth Optional vector of reference state labels in window order.
#' @return One row with WAIC using sequential conditional likelihood factors,
#'   unadjusted Rand index (NA without truth), and maximum R-hat over mu,
#'   theta, P and delta (NA for a single chain or undefined estimates).
#' @details Compare WAIC only for identical observations, ordering and likelihood
#'   units. This score uses full posterior draws and is not held-out forecasting.
#' @export
diagnose_bnb <- function(result, truth=NULL) {
  ri <- rand_index(result$states$state, truth)
  if (!requireNamespace("rstan",quietly=TRUE)) stop("Install rstan.")
  draws <- rstan::extract(result$fit,pars=c("mu","theta","P","delta"))
  rh <- result$parameters[,"Rhat"]
  max_rh <- if (result$fit@sim$chains>=2 && all(is.finite(rh))) max(rh) else NA_real_
  data.frame(WAIC=window_waic(result$input$y,draws), RI=ri, max_Rhat=max_rh)
}
