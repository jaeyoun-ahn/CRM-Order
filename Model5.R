set.seed(101)
source("data_final.R")

# 0. separate N=0 vs N>0 ######################################################
posInd  <- which(S_train_long$y_obs > 0)
zeroInd <- which(S_train_long$y_obs == 0)
N_pos <- length(posInd)
N_zero <- length(zeroInd)


# 1. nimble code for Model5 ###################################################
library(nimble)

set.seed(101)
model <- nimbleCode({
  
  ## (R1, R2) ~ MVLN <=> (logR1, logR2) ~ MVN
  sigma1 ~ dgamma(shape = 1, rate = 1)
  sigma2 ~ dgamma(shape = 1, rate = 1)
  rho    ~ dunif(-1, 1)
  sigma1sq <- pow(sigma1, 2)
  sigma2sq <- pow(sigma2, 2)
  
  ## MVN mean for (logR1, logR2)
  meanLogR[1] <- -0.5 * sigma1sq
  meanLogR[2] <- -0.5 * sigma2sq
  
  ## covariance for (logR1, logR2)
  covLogR[1,1] <- sigma1sq
  covLogR[2,2] <- sigma2sq
  covLogR[1,2] <- rho * sigma1 * sigma2
  covLogR[2,1] <- covLogR[1,2]
  
  for(j in 1:Num_shortform){
    ## (logR1, logR2) ~ MVN
    logR[j, 1:2] ~ dmnorm(meanLogR[1:2], cov = covLogR[1:2,1:2])
    R1[j] <- exp(logR[j, 1])
    R2[j] <- exp(logR[j, 2])
    ## linear predictors
    log(Lambda[j]) <- inprod(X[j, 1:p], beta[1:p])
    log(Mu[j])     <- inprod(X[j, 1:p], alpha[1:p])
  }
  
  ## N likelihood
  for(i in 1:Num_longform){
    N[i] ~ dpois(Lambda[id[i]] * R1[id[i]])
  }
  
  ## S likelihood (S>0 only)
  for(ii in 1:N_pos){
    S[posInd[ii]] ~ dgamma(
      shape = a * N[posInd[ii]],
      scale = Mu[id[posInd[ii]]] * R2[id[posInd[ii]]]
    )
  }
  
  ## priors
  for(k in 1:p){
    beta[k]  ~ dnorm(0, sd = 1)
    alpha[k] ~ dnorm(0, sd = 1)
  }
  a ~ dgamma(shape = 1/3, rate = 1/3)
})


# 2. MCMC ####################################################################
id_long <- as.integer(factor(Y_train_long$id))   # 1467
Num_longform  <- length(Y_train_long$y_obs) # 1467
Num_shortform <- max(id_long)               

# z will not be used though
my.data <- list(
  N = as.integer(Y_train_long$y_obs),
  S = as.numeric(S_train_long$y_obs)
)

my.constants <- list(
  p = p,
  Num_longform  = Num_longform,
  Num_shortform = Num_shortform,
  N_pos = N_pos,
  posInd = as.integer(posInd),
  id = as.integer(id_long),
  X = as.matrix(XX_train)
)

parameters.to.save <- c("a", "beta", "alpha", "R1", "R2", "sigma1", "sigma2", "rho")

n.iter   <- 30000
n.burnin <- 10000
n.chains <- 3

mcmc.output <- nimbleMCMC(code = model,
                          constants = my.constants,
                          data = my.data,
                          monitors = parameters.to.save,
                          niter = n.iter,
                          nburnin = n.burnin,
                          nchains = n.chains,
                          WAIC = TRUE)


# 3. Results of MCMC ##########################################################
mcmc.output$WAIC

library(MCMCvis)
# MCMCsummary(object=mcmc.output$samples, round=3, params=parameters.to.save)
# MCMCtrace(object=mcmc.output$samples,
#           pdf=FALSE,
#           ind=TRUE,
#           params=c("a", "beta", "alpha", "sigma1", "sigma2", "rho"))


# 4. Test validation (test MSE, MAE) ##########################################
## point estimate (median)
beta_est   <- MCMCsummary(object = mcmc.output$samples, round = 6, params = "beta")[, "50%"]
alpha_est  <- MCMCsummary(object = mcmc.output$samples, round = 6, params = "alpha")[, "50%"]
a_est      <- MCMCsummary(object = mcmc.output$samples, round = 6, params = "a")[, "50%"]
sigma1_est <- MCMCsummary(object = mcmc.output$samples, round = 6, params = "sigma1")[, "50%"]
sigma2_est <- MCMCsummary(object = mcmc.output$samples, round = 6, params = "sigma2")[, "50%"]
rho_est    <- MCMCsummary(object = mcmc.output$samples, round = 6, params = "rho")[, "50%"]

## nimble code for R1, R2 (Model5)
model_fixed <- nimbleCode({
  
  sigma1sq <- pow(sigma1, 2)
  sigma2sq <- pow(sigma2, 2)
  
  ## MVN mean for (logR1, logR2)
  meanLogR[1] <- -0.5 * sigma1sq
  meanLogR[2] <- -0.5 * sigma2sq
  
  ## covariance for (logR1, logR2)
  covLogR[1,1] <- sigma1sq
  covLogR[2,2] <- sigma2sq
  covLogR[1,2] <- rho * sigma1 * sigma2
  covLogR[2,1] <- covLogR[1,2]
  
  for(j in 1:Num_shortform){
    
    ## (logR1, logR2) ~ MVN
    logR[j, 1:2] ~ dmnorm(meanLogR[1:2], cov = covLogR[1:2,1:2])
    
    R1[j] <- exp(logR[j, 1])
    R2[j] <- exp(logR[j, 2])
    
    ## linear predictors
    log(Lambda[j]) <- inprod(X[j, 1:p], beta[1:p])
    log(Mu[j])     <- inprod(X[j, 1:p], alpha[1:p])
  }
  
  ## N likelihood (R1)
  for(i in 1:Num_longform){
    N[i] ~ dpois(Lambda[id[i]] * R1[id[i]])
  }
  
  ## S likelihood (S>0 only) (R2)
  for(ii in 1:N_pos){
    S[posInd[ii]] ~ dgamma(
      shape = a * N[posInd[ii]],
      scale = Mu[id[posInd[ii]]] * R2[id[posInd[ii]]]
    )
  }
})

## MCMC for for R1, R2 (Model5)
Num_longform  <- length(Y_train_long$y_obs)
Num_shortform <- max(id_long)

my.data <- list(
  N = as.integer(Y_train_long$y_obs),
  S = as.numeric(S_train_long$y_obs)
)

my.constants.fixed <- list(
  p = p,
  Num_longform  = Num_longform,
  Num_shortform = Num_shortform,
  N_pos  = N_pos,
  posInd = as.integer(posInd),
  id     = as.integer(id_long),
  X      = as.matrix(XX_train),
  
  beta   = as.numeric(beta_est),
  alpha  = as.numeric(alpha_est),
  a      = as.numeric(a_est),
  sigma1 = as.numeric(sigma1_est),
  sigma2 = as.numeric(sigma2_est),
  rho    = as.numeric(rho_est)
)

parameters.to.save.fixed <- c("R1", "R2")

n.iter   <- 30000
n.burnin <- 10000
n.chains <- 3

mcmc.output_fixed <- nimbleMCMC(
  code      = model_fixed,
  constants = my.constants.fixed,
  data      = my.data,
  monitors  = parameters.to.save.fixed,
  niter     = n.iter,
  nburnin   = n.burnin,
  nchains   = n.chains,
  WAIC = TRUE
)

## Results of MCMC
# MCMCsummary(object=mcmc.output_fixed$samples, round=3, params=parameters.to.save.fixed)
# MCMCtrace(object=mcmc.output_fixed$samples,
#           pdf=FALSE,
#           ind=TRUE,
#           params=parameters.to.save.fixed)

## calculate test MSE, MAE
library(coda)

samps_fixed <- rbind(
  as.matrix(mcmc.output_fixed$samples$chain1),
  as.matrix(mcmc.output_fixed$samples$chain2),
  as.matrix(mcmc.output_fixed$samples$chain3)
)

R1_cols <- grep("^R1\\[", colnames(samps_fixed))
R1_post <- samps_fixed[, R1_cols, drop = FALSE]
R1_post_test <- R1_post[, ID_train %in% ID_test, drop = FALSE]

R2_cols <- grep("^R2\\[", colnames(samps_fixed))
R2_post <- samps_fixed[, R2_cols, drop = FALSE]
R2_post_test <- R2_post[, ID_train %in% ID_test, drop = FALSE]

lambda_hat = exp(XX_train[ID_train %in% ID_test, ]%*%beta_est)
mu_hat = exp(XX_train[ID_train %in% ID_test, ]%*%alpha_est)
R12_hat = colMeans(R1_post[, ID_train %in% ID_test]* R2_post[, ID_train %in% ID_test])
R1_hat = colMeans(R1_post[, ID_train %in% ID_test])
R2_hat = colMeans(R2_post[, ID_train %in% ID_test])
ahat = mean(a_est)

Yhat = R1_hat * lambda_hat 
Shat = R12_hat * lambda_hat * mu_hat * ahat

MSE_N <- mean((Y_test - Yhat)^2)
MSE_S <- mean((S_test - Shat)^2)

MAE_N <- mean(abs(Yhat - Y_test))
MAE_S <- mean(abs(Shat - S_test))

c(MSE_N, MSE_S, MAE_N, MAE_S)

est_data <- data.frame(
  id    = ID_test,
  Y_obs = Y_test,
  S_obs = S_test,
  Y_est = as.numeric(Yhat),
  S_est = as.numeric(Shat)
)

# 5. Test posterior predictive log-likelihood #################################
logSumExp <- function(x) {
  m <- max(x)
  m + log(sum(exp(x - m)))
}
logMeanExp <- function(logx) {
  logSumExp(logx) - log(length(logx))
}
rowLogSumExp <- function(mat) {
  if (requireNamespace("matrixStats", quietly = TRUE)) {
    return(matrixStats::rowLogSumExps(mat))
  }
  m <- apply(mat, 1, max)
  m + log(rowSums(exp(mat - m)))
}

## log predictive density of N
pred_pmf_N_test <- function(N_test, R1_post_test, Lambda) {
  
  N_test <- as.integer(N_test)
  Lambda <- as.numeric(Lambda)
  n_obs <- length(N_test)
  out_log <- rep(NA_real_, n_obs)
  
  for (i in seq_len(n_obs)) {
    R1_i <- as.numeric(R1_post_test[, i])
    lamR <- pmax(Lambda[i] * R1_i, .Machine$double.xmin)
    log_p_draw <- dpois(N_test[i], lambda = lamR, log = TRUE)
    out_log[i] <- logMeanExp(log_p_draw)
  }
  
  list(
    pred      = exp(out_log),            # predictive pmf
    logpred   = out_log,                 # log predictive pmf
    lpd_total = sum(out_log, na.rm=TRUE) # total log predictive density
  )
}

N_test_vec <- as.integer(Y_test)

resN <- pred_pmf_N_test(
  N_test       = N_test_vec,
  R1_post_test = R1_post_test,
  Lambda       = lambda_hat
)
resN$lpd_total
mean(resN$logpred)

## log predictive density of S
pred_density_S_test <- function(S_test, R1_post_test, R2_post_test, Lambda, Mu, a, Nmax) {
  
  S_test <- as.numeric(S_test)
  Lambda <- as.numeric(Lambda)
  Mu     <- as.numeric(Mu)
  a      <- as.numeric(a)
  
  n_obs <- length(S_test)
  out_log <- rep(NA_real_, n_obs)
  
  n_vec <- 1:Nmax
  log_fact <- lfactorial(n_vec)
  shapes <- a * n_vec
  lgam_shapes <- lgamma(shapes)
  
  for (i in seq_len(n_obs)) {
    
    R1_i <- as.numeric(R1_post_test[, i])
    R2_i <- as.numeric(R2_post_test[, i])
    
    lamR <- pmax(Lambda[i] * R1_i, .Machine$double.xmin)
    
    ## S = 0  =>  P(S=0) = P(N=0) under this model
    if (S_test[i] == 0) {
      out_log[i] <- logMeanExp(-lamR)
      next
    }
    
    s <- S_test[i]
    theta <- pmax(Mu[i] * R2_i, .Machine$double.xmin)
    log_theta <- log(theta)
    log_lamR  <- log(lamR)
    
    ## log Pois(n | lamR), draw x Nmax
    log_pois <- tcrossprod(log_lamR, n_vec) - lamR
    log_pois <- sweep(log_pois, 2, log_fact, "-")
    
    ## log Gamma(s | shape = a*n, scale = theta), except terms handled separately
    base <- log_pois - tcrossprod(log_theta, shapes)
    base <- sweep(base, 2, lgam_shapes, "-")
    
    add <- (shapes - 1) * log(s)
    log_comp <- sweep(base, 2, add, "+")
    log_comp <- sweep(log_comp, 1, s / theta, "-")
    
    ## for each draw: sum over latent N = 1,...,Nmax
    log_mix_draw <- rowLogSumExp(log_comp)
    
    ## average over posterior draws
    out_log[i] <- logMeanExp(log_mix_draw)
  }
  
  list(
    pred      = exp(out_log),
    logpred   = out_log,
    lpd_total = sum(out_log, na.rm = TRUE)
  )
}

S_test_vec <- as.numeric(S_test)

resS <- pred_density_S_test(
  S_test       = S_test_vec,
  R1_post_test = R1_post_test,
  R2_post_test = R2_post_test,
  Lambda       = lambda_hat,
  Mu           = mu_hat,
  a            = a_est,
  Nmax         = 100
)

out_df_S <- data.frame(
  S_test  = S_test_vec,
  pred    = resS$pred,
  logpred = resS$logpred
)

head(out_df_S)
resS$lpd_total

# hist(resS$pred)
# plot(out_df_S$S_test, out_df_S$pred)
# hist(out_df_S$pred[out_df_S$S_test == 0])






# ###### save results ######
# model5_results <- list(
#   beta_est     = beta_est,     # length 8
#   alpha_est    = alpha_est,    # length 8
#   a_est        = a_est,  
#   sigma1_est   = sigma1_est,
#   sigma2_est   = sigma2_est,
#   rho_est      = rho_est,
#   lambda_hat   = lambda_hat,   # test 253x1
#   mu_hat       = mu_hat,       # test 253x1
#   ahat         = ahat,
#   R1_post      = R1_post,      # train 60000x409
#   R1_post_test = R1_post_test, # test 60000x253
#   R2_post      = R2_post,      # train 60000x409
#   R2_post_test = R2_post_test, # test 60000x253
#   R1_hat       = R1_hat,       # test 253
#   R2_hat       = R2_hat,       # test 253
#   R12_hat      = R12_hat,      # test 253
#   Yhat         = Yhat,         # test 253
#   Shat         = Shat,         # test 253
#   resN         = resN,         # log predictive density of N
#   resS         = resS,         # log predictive density of S
#   
#   p = p, 
#   N_pos  = N_pos, 
#   posInd = as.integer(posInd), 
#   id_long = as.integer(id_long)
#   
# )
# 
# saveRDS(model5_results, file = "model5_results.rds", compress = "xz")




