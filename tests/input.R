library(TrAMLine)
A <- matrix(1:8,2,dimnames=list(c("p","q"),letters[1:4]))
B <- matrix(c(1,0,1,1),2,dimnames=list(c("q","p"),c("X","Y")))
t <- c(d=3,c=2,a=0,b=1)
x <- aggregate_bnb(A,B,t,2)
stopifnot(all(x$counts==matrix(c(6,10,14,26),2)),all(x$windows$n_cells==2),
          ncol(bnb_example())==1000)
bad <- function(expr) inherits(try(expr,silent=TRUE),"try-error")
stopifnot(bad(aggregate_bnb(A,B,t[-1],2)), bad(aggregate_bnb(A,B,t^4,3)),
          bad(aggregate_bnb(A/2,B,t,2)),bad(fit_bnb(x$counts[,2:1],"X")))
s <- aggregate_bnb(Matrix::Matrix(A,sparse=TRUE),Matrix::Matrix(B,sparse=TRUE),t,2)
stopifnot(all(s$counts==x$counts))
