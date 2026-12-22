// Reconstruction from the BNB-HMM manuscript, one ordered series per fit.
data {
  int<lower=2> N;
  array[N] int<lower=0> y;
  real<lower=0> a_mu;
  real<lower=0> b_mu;
  real log_K_mean;
  real<lower=0> log_K_sd;
  array[3] vector<lower=0>[3] alpha_P;
  vector<lower=0>[3] alpha_delta;
}
parameters {
  positive_ordered[3] mu;
  vector[3] log_K;
  array[3] simplex[3] P;
  simplex[3] delta;
}
transformed parameters {
  vector[3] theta = exp(-log_K);
}
model {
  matrix[3,3] A;
  matrix[3,N] emission;
  mu ~ gamma(a_mu,b_mu);
  log_K ~ normal(log_K_mean,log_K_sd);
  delta ~ dirichlet(alpha_delta);
  for (k in 1:3) {
    P[k] ~ dirichlet(alpha_P[k]);
    A[k] = P[k]';
    for (t in 1:N)
      emission[k,t] = neg_binomial_2_lpmf(y[t] | mu[k],theta[k]);
  }
  // Center each column to avoid underflow for large counts.
  for (t in 1:N) {
    real offset = max(emission[,t]);
    emission[,t] = emission[,t] - offset;
    target += offset;
  }
  target += hmm_marginal(emission,A,delta);
}
generated quantities {
  matrix[3,N] prob;
  {
    matrix[3,3] A;
    matrix[3,N] emission;
    for (k in 1:3) {
      A[k] = P[k]';
      for (t in 1:N)
        emission[k,t] = neg_binomial_2_lpmf(y[t] | mu[k],theta[k]);
    }
    for (t in 1:N)
      emission[,t] = emission[,t] - max(emission[,t]);
    // Normalize both passes at every step for long series.
    {
      vector[3] beta = rep_vector(1.0,3);
      prob[,1] = softmax(log(delta) + emission[,1]);
      for (t in 2:N)
        prob[,t] = softmax(log(A' * prob[,t-1]) + emission[,t]);
      for (i in 1:(N-1)) {
        int t = N-i;
        beta = A * softmax(emission[,t+1] + log(beta));
        prob[,t] = softmax(log(prob[,t]) + log(beta));
      }
    }
  }
}
