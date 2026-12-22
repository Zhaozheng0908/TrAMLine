# TrAMLine

Development reconstruction of a three-state Bayesian negative binomial HMM.
Use one trajectory and one biological replicate per matrix. Each fit uses one
motif. The model does not pool motifs or account for differences in sequencing
depth, cell coverage or window length.

## Model overview

[![TrAMLine workflow from single-cell pseudotime ordering to a three-state hidden Markov model and inferred motif accessibility states](man/figures/tramline-overview.png)](man/figures/tramline-overview.png)

**Figure 1. Tracking motif accessibility along pseudotime.**
**(A)** Single-cell RNA and chromatin accessibility profiles inform the pseudotime trajectory.
**(B)** A heatmap shows how motif activity varies along that trajectory.
**(C)** The hidden Markov model allows transitions among low, moderate (labeled intermediate in the figure), and high accessibility states.
**(D)** Bayesian inference combines priors with the negative binomial count likelihood to estimate state probabilities at each window.
**(E)** An example shows motif counts colored by inferred state.

## Installation

This repository is private. Ask the maintainer for access if needed.
If you haven't configured a GitHub token in R, sign in from a terminal with [GitHub CLI](https://cli.github.com/) using
`gh auth login`. Skip this step if `gh auth status` shows the correct account.

In R or RStudio, install the dependencies once. Model fitting requires
RStan 2.32 or later and a working C++ toolchain. See the
[RStan setup guide](https://github.com/stan-dev/rstan/wiki/RStan-Getting-Started)
for your operating system.

```r
install.packages(c("devtools", "rstan"))
```

If R already has a valid `GITHUB_PAT` with read access to this repository,
install TrAMLine directly.

```r
devtools::install_github("Zhaozheng0908/TrAMLine")
```

If you signed in with GitHub CLI instead, run this command in R to use
that login without saving a token in your script.

```r
devtools::install_github(
  "Zhaozheng0908/TrAMLine",
  auth_token = system2("gh", "auth token", stdout = TRUE),
  upgrade = "never"
)
```

Restart R if you had an older version loaded. Verify the installation
without fitting a model.

```r
library(TrAMLine)
packageVersion("TrAMLine")
dim(bnb_example())  # 1 motif and 1000 windows
```

## Run the example

The first fit compiles the Stan program and runs four chains sequentially.

```r
library(TrAMLine)
Y <- bnb_example()
result <- fit_bnb(Y, "simulated")
head(result$states)
result$parameters
rstan::check_hmc_diagnostics(result$fit)
```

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

The function normalizes and rescales pseudotime to [0,1] and uses equal-width, left-closed
bins with 1 included in the final bin. It computes Y = transpose(B) %*% (A %*% W)
where W assigns cells to bins. Check cell and fragment totals before fitting.
Test sensitivity to bin count. Empty bins stop processing. For real trajectories
with sufficient variation use `fit_bnb(x$counts, "motif_id")`. Pass
`model=result$model` to reuse a compiled model.

## Interpretation

Ordered means define low, moderate and high count states. The variance is
mu + mu^2/theta. State probabilities are smoothed over the full trajectory.
Each label is the state with the highest posterior probability at that window.
The middle probability column and label changed from intermediate to moderate in 0.1.0.9001.

## Inspect WAIC, RI and R-hat

```r
# For the bundled simulation fitted above
truth <- read.csv(system.file("extdata", "design_b_sc4_simulated_data.csv",
                              package="TrAMLine"))$state_num
diagnose_bnb(result, truth)
# For an unlabeled trajectory use diagnose_bnb(result)
result$parameters[, "Rhat"]
```

* WAIC uses one conditional likelihood per window given earlier counts,
  integrating out hidden states. Lower is preferable for the same data, order
  and likelihood units. The original study's units remain unverified.
  This score does not measure held-out forecasting accuracy.
* RI is the unadjusted Rand index. A value of 1 indicates perfect agreement
  up to relabeling. It is NA without reference labels in matching window order.
* max_Rhat summarizes chain mixing across emission and transition parameters
  and initial probabilities. Look for values near 1. Also check effective
  sample sizes and divergences. A single chain gives NA.

Four sequential chains default to 4000 iterations each with 2000 warmup.
The reconstructed defaults are Gamma(shape=2, rate=2/mean(y)) for ordered
means, Normal(log(1/25),1) for log inverse dispersion and unit Dirichlet
concentrations for transitions and initial probabilities. Verify these
provisional priors before reporting results.
