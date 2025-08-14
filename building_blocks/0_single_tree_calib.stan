//
// This Stan program defines a simple linear regression model,
// where we model an annual-resolution proxy (e.g. TRW) as a linear function of observed climate (e.g precip)
//
// The input data is two time series -- that is, two vectors of length 'N_years': proxy and climate
data {
  int<lower=0> N_years;
  vector[N_years] climate;
  vector[N_years] proxy;
}
parameters {
  real alpha;
  real beta;
  real<lower=0> sigma;
}
model {
  proxy ~ normal(alpha + beta * climate, sigma);
}
