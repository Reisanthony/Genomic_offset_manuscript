

data{
    int<lower=1> N; /* # of observations */
    int<lower=1> K; /* # of covariates */
    int<lower=1> S; /* # of sites */
    int<lower=1, upper=S> ss[N]; /* site index */
    int<lower=0, upper=1> y[N]; /* PA data */
    row_vector[K] X[N]; /* Covariate matrix */
}

parameters{
    vector[S] alpha; /* Intercepts per site */
    vector[K] beta[S]; /* Regression coefficients per site */


    real mu_alpha; /* hierarchical means for each site Intercepts*/
    real<lower=0> sigma_alpha; /* hierarchical sds for each site Intercepts*/

    vector[K] mu; /* hierarchical means for each site Regression coefficients*/
    vector<lower=0>[K] sigma; /* hierarchical sds for each site Regression coefficients*/
}


model{
     target += normal_lpdf(mu_alpha | 0, 20); 
     target += gamma_lpdf(sigma_alpha | 2, 0.1);
    for (k in 1:K) {
        target += normal_lpdf(mu[k] | 0, 20);
        target += gamma_lpdf(sigma[k] | 2, 0.1);
    }

 for(s in 1:S){
    target += normal_lpdf(alpha[s] | mu_alpha, sigma_alpha); /* Prior on intercepts */
      for (k in 1:K) {    
        target += normal_lpdf(beta[s, k] | mu[k], sigma[k]);/* Prior on regression coefficients */ 
        }
    }	
    
    for(n in 1:N){
        target += bernoulli_logit_lpmf(y[n] | alpha[ss[n]] + X[n] * beta[ss[n]]);
    }
}



