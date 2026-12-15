// ==============================================================================
// Coupled Smooth-Liebig p-Norm Supply-Demand Model (Bayesian QUEFTS)
// Jointly models Main-Product Yield (dt/ha DM) and Whole-Plant P Uptake (kg P/ha)
// via ONE shared soil-P supply P_supply(STP, covariates) and ONE shared
// multiplicative pedoclimatic ceiling Y_pot(crop, site, year).
//
// Overflow-proof log-sum-exp formulation:
//   ln_Y_pot = ln_A[c] + u_site[s] + u_sy[sy]
//   ln_P_sup = log_sum_exp(ln_s0[c], ln_s1[c] + ln_STP) + X * beta
//   ln_mu_Y  = -(1/p) * log_sum_exp(-p * ln_Y_pot, -p * (ln_P_sup - ln_Cmin[c]))
//   ln_mu_U  = -(1/p) * log_sum_exp(-p * (ln_Y_pot + ln_Cmax[c]), -p * ln_P_sup)
// where Cmax[c] = Cmin[c] * (1 + exp(ln_dlux[c])) > Cmin[c].
// ==============================================================================

data {
  int<lower=1> N;
  int<lower=1> C;
  int<lower=1> S;
  int<lower=1> SY;
  int<lower=0> K;

  array[N] int<lower=1, upper=C>  crop;
  array[N] int<lower=1, upper=S>  site;
  array[N] int<lower=1, upper=SY> sy;

  vector[N] ln_STP;
  matrix[N, K] X;
  vector[N] Y;
  vector[N] U;

  // Domain-anchored prior centers from official Agroscope GRUD norms (zero data peeking!)
  vector[C] ln_A_prior_mu;
  vector[C] ln_Cmin_prior_mu;
}

parameters {
  vector[C] ln_A;
  real<lower=0> sd_site;
  vector[S] z_site;
  real<lower=0> sd_sy;
  vector[SY] z_sy;

  vector[C] ln_s0;
  vector[C] ln_s1;
  vector[K] beta;

  vector[C] ln_Cmin;
  vector[C] ln_dlux;
  real ln_p;

  vector<lower=0>[C] sigma_Y;
  vector<lower=0>[C] sigma_U;
  vector<lower=-0.95, upper=0.95>[C] rho;
}

transformed parameters {
  vector[S] u_site = sd_site * z_site;
  vector[SY] u_sy  = sd_sy * z_sy;
  real<lower=0> p_norm = exp(ln_p);
  vector[C] ln_Cmax = ln_Cmin + log1p_exp(ln_dlux);

  vector[N] mu_Y;
  vector[N] mu_U;

  {
    vector[N] eta_cov = (K > 0) ? (X * beta) : rep_vector(0.0, N);
    real inv_p = inv(p_norm);
    for (n in 1:N) {
      int c = crop[n];
      real ln_Ypot = ln_A[c] + u_site[site[n]] + u_sy[sy[n]];
      real ln_Psup = log_sum_exp(ln_s0[c], ln_s1[c] + ln_STP[n]) + eta_cov[n];
      real ln_YP   = ln_Psup - ln_Cmin[c];
      real ln_Umax = ln_Ypot + ln_Cmax[c];

      mu_Y[n] = exp(-inv_p * log_sum_exp(-p_norm * ln_Ypot, -p_norm * ln_YP));
      mu_U[n] = exp(-inv_p * log_sum_exp(-p_norm * ln_Umax, -p_norm * ln_Psup));
    }
  }
}

model {
  // Weakly informative, physically grounded priors
  ln_A    ~ normal(ln_A_prior_mu, 0.5);
  sd_site ~ exponential(5.0);      // log-scale multiplicative site SD (prior mean 0.20)
  z_site  ~ std_normal();
  sd_sy   ~ exponential(5.0);      // log-scale multiplicative site-year SD (prior mean 0.20)
  z_sy    ~ std_normal();

  ln_s0   ~ normal(3.0, 1.5);      // baseline P supply ~ 20 kg P/ha (wide 1-400)
  ln_s1   ~ normal(3.5, 1.5);      // supply slope ~ 33 kg P/ha per mg/kg P_CO2
  if (K > 0) beta ~ normal(0.0, 0.5);

  ln_Cmin ~ normal(ln_Cmin_prior_mu, 0.4); // GRUD-anchored dilution floor (factor 0.45x to 2.2x)
  ln_dlux ~ normal(-1.0, 0.8);             // luxury fraction delta_lux median ~ 0.37 (+37% above Cmin)
  ln_p    ~ normal(0.7, 0.6);              // Liebig sharpness p median ~ 2.0 (95% CI [0.6, 6.5])

  sigma_Y ~ exponential(0.1);
  sigma_U ~ exponential(0.2);
  rho     ~ normal(0.5, 0.35);

  // Exact bivariate Normal likelihood with crop-specific residual correlation rho[c]
  for (n in 1:N) {
    int c = crop[n];
    real sY = sigma_Y[c];
    real sU = sigma_U[c];
    real rc = rho[c];
    real omr2 = 1.0 - square(rc);
    real zY = (Y[n] - mu_Y[n]) / sY;
    real zU = (U[n] - mu_U[n]) / sU;
    target += -log(2.0 * pi() * sY * sU) - 0.5 * log(omr2)
              - 0.5 * (square(zY) - 2.0 * rc * zY * zU + square(zU)) / omr2;
  }
}

generated quantities {
  // Derived physiological constants in intuitive agronomic units (g P / kg main-product DM = 10 * kg P / dt)
  vector[C] A_pot_dt_ha     = exp(ln_A);
  vector[C] Cmin_g_per_kgDM = 10.0 * exp(ln_Cmin);
  vector[C] Cmax_g_per_kgDM = 10.0 * exp(ln_Cmax);
  vector[C] delta_lux       = exp(ln_dlux);

  // Separate marginal log-likelihoods for apples-to-apples PSIS-LOO against univariate models
  vector[N] log_lik_Y;
  vector[N] log_lik_U;
  vector[N] log_lik_joint;

  for (n in 1:N) {
    int c = crop[n];
    real sY = sigma_Y[c];
    real sU = sigma_U[c];
    real rc = rho[c];
    real omr2 = 1.0 - square(rc);
    real zY = (Y[n] - mu_Y[n]) / sY;
    real zU = (U[n] - mu_U[n]) / sU;

    log_lik_Y[n] = normal_lpdf(Y[n] | mu_Y[n], sY);
    log_lik_U[n] = normal_lpdf(U[n] | mu_U[n], sU);
    log_lik_joint[n] = -log(2.0 * pi() * sY * sU) - 0.5 * log(omr2)
                       - 0.5 * (square(zY) - 2.0 * rc * zY * zU + square(zU)) / omr2;
  }
}
