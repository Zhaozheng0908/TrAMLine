# TrAMLine

Development reconstruction of a three-state Bayesian negative binomial HMM.
Use one trajectory and one biological replicate per matrix. Each fit uses one
motif. The model does not pool motifs or account for differences in sequencing
depth, cell coverage or window length.

## Run the example

From the package folder in R, run `devtools::load_all(".")` or install with
`R CMD INSTALL .` and run the following in R. Fitting requires RStan >= 2.32
and a C++ toolchain. The first fit compiles the Stan program.

```r
library(TrAMLine)
Y <- bnb_example()
result <- fit_bnb(Y, "simulated")
head(result$states)
result$parameters
rstan::check_hmc_diagnostics(result$fit)
```

The bundled CSV is a recovered Design B, Scenario 4 simulation with 1,000
ordered observations. Only time and y enter the example. Hidden labels
are for evaluation. This is not the complete simulation study.

## Input options

1. Already aggregated? Use a numeric matrix Y with unique motif IDs as row
names and column names "1", "2", ..., "T" in order. Use total fragment counts,
including observed zeros. Do not use z-scores, percentages or imputed missing
windows. Keep motif symbols, actual boundaries and sample labels in metadata.
2. Starting from peak counts? Supply a peak-by-cell count matrix A, a binary
peak-by-motif matrix B, and numeric pseudotime named by cell ID. Use ordinary
matrices or numeric sparse matrices such as dgCMatrix. Peak and cell IDs must
match exactly. Subset one donor, replicate and branch before calling.

```r
# Toy example for aggregation only
A <- matrix(1:8, 2, dimnames=list(c("p1","p2"), letters[1:4]))
B <- matrix(c(1,0,1,1), 2, dimnames=list(c("p1","p2"), c("m1","m2")))
x <- aggregate_bnb(A, B, c(a=0,b=1,c=2,d=3), windows=2)
x$counts
x$windows
```

The function rescales pseudotime to [0,1] and uses equal-width, left-closed
bins with 1 included in the final bin. It computes Y = transpose(B) %*% (A %*% W)
where W assigns cells to bins. Check cell and fragment totals before fitting.
Test sensitivity to bin count. Empty bins stop processing. For real trajectories
with sufficient variation use `fit_bnb(x$counts, "motif_id")`. Pass
`model=result$model` to reuse a compiled model.

## Interpretation

Ordered means define low, intermediate and high count states. Variance is
mu + mu^2/theta. State probabilities are smoothed over the full trajectory.
Labels are pointwise posterior maxima. Inspect R-hat, ESS and divergences.
Four sequential chains default to 4000 iterations each with 2000 warmup.
The reconstructed defaults are Gamma(shape=2, rate=2/mean(y)) for ordered
means, Normal(log(1/25),1) for log inverse dispersion and unit Dirichlet
concentrations for transitions and initial probabilities. Verify these
provisional priors before reporting results. The package does not reproduce
the manuscript's WAIC or simulation comparisons.
