
// Data
data {
  int<lower=0> n0; // number of control participants
  int<lower=0> n1; // number of treatment participants
  
  int<lower=0> y0; // number of control events
  int<lower=0> y1; // number of treatment events
  
  
  vector[n0+n1] trt; // treatment indicator (0 = control, 1 = treatment)
}

// Transformed data
transformed data {
  int<lower=0> N = n0 + n1; // total number of participants
  int<lower=0> y[N]; // vector of events
  
  // fill in the event vector
  for (i in 1:n0) {
    y[i] = y0;
  }
  for (i in (n0+1):N) {
    y[i] = y1;
  }
}

// Parameters
parameters {
  real beta_0; // intercept (control log-odds)
  real beta_1; // treatment effect
  
}

// Model
model {
  //// priors
  beta_0 ~ normal(0,2.5);
  beta_1 ~ normal(0,2.5);
  
  //// likelihood
  y0 ~ binomial_logit(n0, beta_0);
  y1 ~ binomial_logit(n1, beta_0 + beta_1);
}

