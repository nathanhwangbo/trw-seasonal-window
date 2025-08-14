//
// This Stan program defines a simple linear regression model,
// where we model proxy as a linear function of observed climate 
//

// The input data is two vectors: proxy is of length N_years and climate is of length N_years_obs, where N_years > N_years_obs
data {
  int<lower=0> N_years;
  int<lower=0> N_years_obs;
  vector[N_years_obs] climate_obs;
  vector[N_years] proxy;
}
transformed data {
  int<lower=0> N_years_mis;
  N_years_mis = N_years - N_years_obs;
}
parameters {
  real alpha;
  real beta;
  real<lower=0> sigma;
  vector[N_years_mis] climate_mis;
}
transformed parameters{
  vector[N_years] climate;
  climate[1:N_years_mis] = climate_mis;
  climate[N_years_mis+1:N_years] = climate_obs;
}
model {
  climate_mis ~ normal(0, 5);
  proxy ~ normal(alpha + beta * climate, sigma);
}
