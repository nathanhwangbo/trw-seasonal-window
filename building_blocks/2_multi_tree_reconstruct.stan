data {
  int<lower=0> N_years; // total number of years we have ANY tree ring data
  int<lower=0> N_years_obs; // total number of years we have clim data
  int<lower=0> N_trees;

  vector[N_years_obs] climate_obs;
  array[N_trees] int s; // length of each tree ring series
  array[N_trees] int start_years; // start year of each tree
  vector[sum(s)] proxy; // long vector with all trees concatenated

}

transformed data {
  int<lower=0> N_years_mis;
  int<lower=0> reconstruction_start_year;
  array[N_trees] int start_index; // the clim index corresponding to the tree's start year

  N_years_mis = N_years - N_years_obs;
  reconstruction_start_year = min(start_years);

  for(i in 1:N_trees){
    start_index[i] = start_years[i] - reconstruction_start_year + 1;
  }
}

parameters {
  real alpha;
  real beta;
  real<lower=0> sigma;
  vector[N_years_mis] climate_mis;
}

transformed parameters {
  vector[N_years] climate;
  climate[1:N_years_mis] = climate_mis;
  climate[N_years_mis+1:N_years] = climate_obs;
}

model {
  climate_mis ~ normal(0, 5);

  int pos;
  pos = 1;
  for(i in 1:N_trees){
    segment(proxy, pos, s[i]) ~ normal(alpha + beta*segment(climate, start_index[i], s[i]), sigma);
    pos = pos + s[i];
  }
}
