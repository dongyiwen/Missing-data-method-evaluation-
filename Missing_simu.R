rm(list=ls())
set.seed(123)

library(MASS)      
library(mvtnorm)   
library(Matrix)

n_sub  <- 50
n_bio  <- 14
n_time <- 9
#n_sim  <- 50

time_vec <- 1:n_time

Phi <- matrix(1, nrow = 14, ncol = 14)

Phi[1,2]  <- 0.30; Phi[1,3]  <- 0.29; Phi[1,4]  <- 0.74; Phi[1,5]  <- 0.77
Phi[1,6]  <- 0.19; Phi[1,7]  <- 0.25; Phi[1,8]  <- 0.66; Phi[1,9]  <- 0.70
Phi[1,10] <- 0.82; Phi[1,11] <- 0.20; Phi[1,12] <- 0.77; Phi[1,13] <- 0.84
Phi[1,14] <- 0.30

Phi[2,3]  <- 0.54; Phi[2,4]  <- 0.52; Phi[2,5]  <- 0.28; Phi[2,6]  <- 0.84
Phi[2,7]  <- 0.98; Phi[2,8]  <- 0.83; Phi[2,9]  <- 0.76; Phi[2,10] <- 0.13
Phi[2,11] <- 0.85; Phi[2,12] <- 0.60; Phi[2,13] <- 0.35; Phi[2,14] <- 0.58

Phi[3,4]  <- 0.33; Phi[3,5]  <- 0.17; Phi[3,6]  <- 0.45; Phi[3,7]  <- 0.54
Phi[3,8]  <- 0.55; Phi[3,9]  <- 0.48; Phi[3,10] <- 0.17; Phi[3,11] <- 0.46
Phi[3,12] <- 0.50; Phi[3,13] <- 0.37; Phi[3,14] <- 0.26

Phi[4,5]  <- 0.91; Phi[4,6]  <- 0.39; Phi[4,7]  <- 0.43; Phi[4,8]  <- 0.72
Phi[4,9]  <- 0.72; Phi[4,10] <- 0.80; Phi[4,11] <- 0.34; Phi[4,12] <- 0.74
Phi[4,13] <- 0.65; Phi[4,14] <- 0.42

Phi[5,6]  <- 0.19; Phi[5,7]  <- 0.19; Phi[5,8]  <- 0.56; Phi[5,9]  <- 0.63
Phi[5,10] <- 0.94; Phi[5,11] <- 0.07; Phi[5,12] <- 0.68; Phi[5,13] <- 0.74
Phi[5,14] <- 0.27

Phi[6,7]  <- 0.83; Phi[6,8]  <- 0.66; Phi[6,9]  <- 0.64; Phi[6,10] <- 0.03
Phi[6,11] <- 0.77; Phi[6,12] <- 0.48; Phi[6,13] <- 0.24; Phi[6,14] <- 0.41

Phi[7,8]  <- 0.79; Phi[7,9]  <- 0.71; Phi[7,10] <- 0.05; Phi[7,11] <- 0.84
Phi[7,12] <- 0.53; Phi[7,13] <- 0.28; Phi[7,14] <- 0.55

Phi[8,9]  <- 0.95; Phi[8,10] <- 0.50; Phi[8,11] <- 0.70; Phi[8,12] <- 0.83
Phi[8,13] <- 0.68; Phi[8,14] <- 0.67

Phi[9,10] <- 1.00; Phi[9,11] <- 0.59; Phi[9,12] <- 0.90
Phi[9,13] <- 0.78; Phi[9,14] <- 0.61

Phi[10,11] <- -0.05; Phi[10,12] <- 0.67; Phi[10,13] <- 0.82
Phi[10,14] <- 0.22

Phi[11,12] <- 0.48; Phi[11,13] <- 0.22; Phi[11,14] <- 0.51

Phi[12,13] <- 0.88; Phi[12,14] <- 0.50

Phi[13,14] <- 0.36


Phi[lower.tri(Phi)] <- t(Phi)[lower.tri(Phi)]

sigma1 <- c(0.15, 0.17, 0.14, 0.18, 0.30, 0.08, 0.18, 0.08, 0.09,
            0.21, 0.06, 0.11, 0.12, 0.22)   # SD of random intercepts per biomarker
sigmae <- c(0.61, 1.96, 1.39, 1.35, 1.88, 1.18, 2.07, 1.31, 1.08,
            1.15, 1.03, 0.68, 0.58, 0.80)   # SD of residuals per biomarker
rho    <- c(-0.18, -0.14, -0.11, -0.30, -0.27, 0.52,
            -0.13, -0.35, -0.33, -0.22, -0.04, -0.32,
            -0.18, -0.07) 

## AR(1) covariance
CorAR1 <- function(rho, n_time = 9) {
  mat <- matrix(0, n_time, n_time)
  for(i in 1:n_time) {
    for(j in 1:n_time) {
      mat[i, j] <- rho^abs(i - j)
    }
  }
  mat
}

# For simplicity, 3 baseline covariates: sex, diab (2 levels), BMI
# Each is a 14-length vector (1 per biomarker)

mu      <- c(
  5.10, 2.20, 3.54, 5.32, 1.95, 
  -1.47, 5.57, 3.61, 0.13, 0.52, 
  1.95, -0.77, -0.12, -1.32
)
# intercepts
beta_sex <- c(
  -0.36, -0.28,  0.004, -0.51, -0.52,
  -0.12, -0.34, -0.47, -0.29, -0.51,
  -0.24, -0.26, -0.19, -0.02
)

beta_BMI <- c(
  -0.05,  0.04, -0.01, -0.01, -0.03,
  0.04,  0.05, -0.001, -0.003, -0.05,
  0.04,  0.01, -0.03, -0.004
)

beta_diab1 <- c(
  0.19, -0.06, 0.04, 0.19, 0.33,
  0.03, -0.16, 0.13, 0.22, 0.06,
  -0.12, 0.03, 0.007, 0.417
)
# effect of diab==1

beta_diab2 <- c(
  -0.02, 0.29, 0.16, 0.09, 0.16,
  0.41, 0.40, 0.22, 0.17, -0.23,
  0.20, -0.22, -0.23, 0.04
)
# effect of diab==2

beta_t <- c(
  0.06, 0.14, -0.04, -0.08, 0.11,
  0.11, 0.14, 0.07, 0.07, 0.05,
  0.09, 0.009, 0.02, 0.12
)

beta_sex_t <- c(
  0.01, -0.02, -0.05, 0.05, 0.04,
  -0.02, -0.02, -0.0002, -0.03, 0.03,
  0.005, -0.02, -0.04, -0.06
)

beta_diab1_t <- c(
  -0.04, -0.0003, -0.01, 0.02, -0.08,
  0.007, 0.02, -0.001, -0.02, -0.04,
  -0.009, 0.01, 0.02, -0.03
)

beta_diab2_t <- c(
  -0.01, 0.12, 0.06, -0.05, -0.07,
  0.07, 0.12, 0.05, 0.05, 0.03,
  0.09, 0.07, 0.02, 0.08
)

simulate_one_dataset <- function() {
  # Baseline covariates
  sex  <- rbinom(n_sub, 1, 0.45)               
  BMI  <- rnorm(n_sub, mean = 27, sd = 4)
  diab <- sample(c(1, 2), size = n_sub,
                 replace = TRUE, prob = c(0.45, 0.22))  
  
  # Random intercepts: n_sub x n_bio, correlated across biomarkers
  Sigma_a <- diag(sigma1) %*% Phi %*% diag(sigma1)
  Sigma_a <- (Sigma_a + t(Sigma_a))/2
  Sigma_a <- as.matrix(Matrix::nearPD(Sigma_a)$mat)
  
  # Draw random intercepts across biomarkers
  a_mat <- mvrnorm(n = n_sub, mu = rep(0, n_bio), Sigma = Sigma_a)
  # a_mat[i,u] = a_i^(u)
  
  # Create array to store Y: [subject, time, biomarker]
  Y <- array(NA, dim = c(n_sub, n_time, n_bio))
  
  for (u in 1:n_bio) {
    # AR(1) covariance for residuals for biomarker u
    cov_e_u <- sigmae[u]^2 * CorAR1(rho[u], n_time = n_time)
    cov_e_u <- (cov_e_u + t(cov_e_u))/2
    cov_e_u <- as.matrix(Matrix::nearPD(cov_e_u)$mat)
    
    for (i in 1:n_sub) {
      # fixed-effects mean vector over time (length 9)
      eff_diab     <- ifelse(diab[i] == 1, beta_diab1[u], beta_diab2[u])
      eff_diab_t   <- ifelse(diab[i] == 1, beta_diab1_t[u], beta_diab2_t[u])
      
      mu_fixed <- mu[u] +
        beta_sex[u]  * sex[i] +
        beta_BMI[u]  * BMI[i] +
        eff_diab
      
      mean_time <- mu_fixed +
        beta_t[u]      * time_vec +
        beta_sex_t[u]  * sex[i] * time_vec +
        eff_diab_t     * time_vec
      
      # residuals ~ N(mean_time, cov_e_u)
      e_ij <- as.numeric(mvrnorm(1, mu = mean_time, Sigma = cov_e_u))
      
      # add random intercept
      Y[i, , u] <- a_mat[i, u] + e_ij
    }
  }
  
  list(Y = Y, sex = sex, BMI = BMI, diab = diab)
}

apply_dropout <- function(sim) {
  Y   <- sim$Y
  sex <- sim$sex
  BMI <- sim$BMI
  
  R_idx <- array(1, dim = dim(Y))  # 1 = observed, 0 = missing
  
  for (i in 1:n_sub) {
    # j=1 always observed
    for (j in 2:n_time) {
      # use biomarker 14 at previous time
      y14_prev <- Y[i, j - 1, 14]
      
      eta <- -2.5 + 0.1 * sex[i] + 0.01 * BMI[i] + 0.12 * y14_prev
      p_ij <- plogis(eta)  
      
      miss <- rbinom(1, 1, p_ij)   # Rij ~ Bernoulli(pij)
      
      if (miss == 1) {
        R_idx[i, j:n_time, ] <- 0
        break
      }
    }
  }
  
  Y_miss <- Y
  Y_miss[R_idx == 0] <- NA
  
  list(Y_obs = Y_miss, R = R_idx,
       sex = sex, BMI = BMI, diab = sim$diab)
}

library(mice)

make_wide_df <- function(sim_with_miss) {
  Y   <- sim_with_miss$Y_obs
  sex <- sim_with_miss$sex
  BMI <- sim_with_miss$BMI
  diab<- sim_with_miss$diab
  
  n_sub  <- dim(Y)[1]
  n_time <- dim(Y)[2]
  n_bio  <- dim(Y)[3]
  
  df <- data.frame(
    id   = 1:n_sub,
    sex  = sex,
    BMI  = BMI,
    diab = diab
  )
  
  for (u in 1:n_bio) {
    for (j in 1:n_time) {
      colname <- paste0("bio", u, "_t", j)
      df[[colname]] <- Y[, j, u]
    }
  }
  
  df
}

sim        <- simulate_one_dataset()
sim_miss   <- apply_dropout(sim)
wide_df    <- make_wide_df(sim_miss)

# MICEPMM
imp_pmm   <- mice(wide_df, m = 10, method = "pmm", maxit = 5)

# MICart
imp_cart  <- mice(wide_df, m = 10, method = "cart", maxit = 5)

# MIForest
imp_rf    <- mice(wide_df, m = 10, method = "rf", maxit = 5)



# Fit BMI effect for one biomarker and pool across m imputations
fit_BMI_effect <- function(imp_obj, outcome_col) {
  completed_list <- complete(imp_obj, action = "all")  
  
  m <- length(completed_list)
  q <- numeric(m)  
  u <- numeric(m)  
  
  for (mm in 1:m) {
    dat_m <- completed_list[[mm]]
    # Simple linear model: outcome ~ BMI 
    fit <- lm(dat_m[[outcome_col]] ~ dat_m$BMI)
    summ <- summary(fit)
    
    # BMI is the 2nd coefficient (intercept is 1st)
    q[mm] <- coef(fit)[2]                          
    u[mm] <- summ$coefficients[2, 2]^2             
  }
  
  pooled <- pool.scalar(Q = q, U = u, dfcom = Inf)  # Rubin’s rules for scalar
  
  list(beta_hat = pooled$qbar,
       se_hat   = sqrt(pooled$t))
}


one_run_pmm <- function() {

  sim      <- simulate_one_dataset()
  sim_miss <- apply_dropout(sim)
  wide_df  <- make_wide_df(sim_miss)
  
  # 4. MICEPMM
  imp_pmm <- mice(wide_df, m = 10, method = "pmm",
                  maxit = 5, printFlag = FALSE)
  
  # 5. pooled BMI effect for bio1_t1
  res <- fit_BMI_effect(imp_pmm, outcome_col = "bio1_t1")
  
  # return pooled estimate and SE
  res
}

S      <- 10      # number of simulation runs
beta_BMI_true <- beta_BMI[1]   # true BMI effect for biomarker 1

beta_hat_vec <- numeric(S)
se_hat_vec   <- numeric(S)
cover_vec    <- numeric(S)

for (s in 1:S) {
  cat("Simulation", s, "\n")
  
  res <- one_run_pmm()
  beta_hat_vec[s] <- res$beta_hat
  se_hat_vec[s]   <- res$se_hat
  
  # 95% CI
  lower <- beta_hat_vec[s] - 1.96 * se_hat_vec[s]
  upper <- beta_hat_vec[s] + 1.96 * se_hat_vec[s]
  
  cover_vec[s] <- (beta_BMI_true >= lower) && (beta_BMI_true <= upper)
}

# Bias
bias_pmm_bio1 <- mean(beta_hat_vec - beta_BMI_true)

# MSE
mse_pmm_bio1 <- mean((beta_hat_vec - beta_BMI_true)^2)

# Coverage
coverage_pmm_bio1 <- mean(cover_vec)

bias_pmm_bio1
mse_pmm_bio1
coverage_pmm_bio1




