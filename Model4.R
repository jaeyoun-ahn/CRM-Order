set.seed(101)
source("data_final.R")

# 0. separate N=0 vs N>0 ######################################################
posInd  <- which(S_train_long$y_obs > 0)
zeroInd <- which(S_train_long$y_obs == 0)
N_pos <- length(posInd)
N_zero <- length(zeroInd)


# 1. nimble code for Model4 ###################################################
library(nimble)

set.seed(101)
model <- nimbleCode({
  for(j in 1:Num_shortform){
    log(R[j]) ~ dnorm(mean = -0.5*(sigma^2), sd = sigma )
    log(Lambda[j]) <- inprod(X[j, 1:p], beta[1:p])
    log(Mu[j])     <- inprod(X[j, 1:p], alpha[1:p])
  }
  
  ## N likelihood for ALL observations (simpler)
  for(i in 1:Num_longform){
    N[i] ~ dpois(Lambda[id[i]] * (R[id[i]])^(real_b)) # real_b = b+a > a
  }
  
  ## S likelihood only when S>0 (posInd)
  for(ii in 1:N_pos){
    S[posInd[ii]] ~ dgamma(
      shape = a * N[posInd[ii]],
      scale = Mu[id[posInd[ii]]] * R[id[posInd[ii]]]
    )
  }
  
  for(k in 1:p){
    beta[k]  ~ dnorm(0, sd = 1)
    alpha[k] ~ dnorm(0, sd = 1)
  }
  
  a ~ dgamma(shape=1/3, rate=1/3)
  real_b ~ dgamma(shape=1/3, rate=1/3)
  sigma ~ dgamma(shape=1, rate=1)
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

parameters.to.save <- c("a", "beta", "alpha", "sigma", "real_b")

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
# par(mar=c(1,1,1,1))
# 
# ## beta
# MCMCsummary(object = mcmc.output$samples, round = 2, params = "beta")
# MCMCplot(object = mcmc.output$samples, 
#          params = 'beta')
# MCMCtrace(object = mcmc.output$samples,
#           pdf = FALSE, # no export to PDF
#           ind = TRUE, # separate density lines per chain
#           params = "beta")
# 
# ## alpha
# MCMCsummary(object = mcmc.output$samples, round = 2, params = "alpha")
# MCMCplot(object = mcmc.output$samples, 
#          params = 'alpha')
# MCMCtrace(object = mcmc.output$samples,
#           pdf = FALSE, # no export to PDF
#           ind = TRUE, # separate density lines per chain
#           params = "alpha")
# 
# ## a
# MCMCsummary(object = mcmc.output$samples, round = 2, params = "a")
# MCMCplot(object = mcmc.output$samples, 
#          params = 'a')
# MCMCtrace(object = mcmc.output$samples,
#           pdf = FALSE, # no export to PDF
#           ind = TRUE, # separate density lines per chain
#           params = "a")
# a_samples <- c(mcmc.output$samples$chain1[,'a'], 
#                mcmc.output$samples$chain2[,'a'],
#                mcmc.output$samples$chain3[,'a'])
# 
# ## sigma
# MCMCsummary(object = mcmc.output$samples, round = 2, params = "sigma")
# MCMCplot(object = mcmc.output$samples, 
#          params = 'sigma')
# MCMCtrace(object = mcmc.output$samples,
#           pdf = FALSE, # no export to PDF
#           ind = TRUE, # separate density lines per chain
#           params = "sigma")
# 
# ## real_b
# MCMCsummary(object = mcmc.output$samples, round = 2, params = "real_b")
# MCMCplot(object = mcmc.output$samples, 
#          params = 'real_b')
# MCMCtrace(object = mcmc.output$samples,
#           pdf = FALSE, # no export to PDF
#           ind = TRUE, # separate density lines per chain
#           params = "real_b")


# 4. Test validation (test MSE, MAE) ##########################################
## point estimate (median)
beta_est  <- MCMCsummary(object = mcmc.output$samples, round = 2, params = "beta")[, '50%']
alpha_est <- MCMCsummary(object = mcmc.output$samples, round = 2, params = "alpha")[, '50%']
a_est     <- MCMCsummary(object = mcmc.output$samples, round = 2, params = "a")[, '50%']
sigma_est <- MCMCsummary(object = mcmc.output$samples, round = 2, params = "sigma")[, '50%']
b_est     <- MCMCsummary(object = mcmc.output$samples, round = 2, params = "real_b")[, '50%']

## nimble code for R (Model4)
model_fixed <- nimbleCode({
  for(j in 1:Num_shortform){
    log(R[j]) ~ dnorm(mean = -0.5*(sigma^2), sd = sigma )
    log(Lambda[j]) <- inprod(X[j, 1:p], beta[1:p])
    log(Mu[j])     <- inprod(X[j, 1:p], alpha[1:p])
  }
  
  ## N likelihood for ALL observations (simpler)
  for(i in 1:Num_longform){
    N[i] ~ dpois(Lambda[id[i]] * (R[id[i]]^b)   )
  }
  
  ## S likelihood only when S>0 (posInd)
  for(ii in 1:N_pos){
    S[posInd[ii]] ~ dgamma(
      shape = a * N[posInd[ii]],
      scale = Mu[id[posInd[ii]]] * R[id[posInd[ii]]]
    )
  }
})

## MCMC for for R (Model4)
Num_longform  <- length(Y_train_long$y_obs) # 1467
Num_shortform <- max(id_long)               

# z will not be used though
my.data <- list(
  N = as.integer(Y_train_long$y_obs),
  S = as.numeric(S_train_long$y_obs)
)

my.constants.fixed <- list(
  p = p,
  Num_longform  = Num_longform,
  Num_shortform = Num_shortform,
  N_pos = N_pos,
  posInd = as.integer(posInd),
  id = as.integer(id_long),
  X = as.matrix(XX_train),
  beta = beta_est,
  alpha = alpha_est,
  a = a_est, 
  sigma = sigma_est,
  b = b_est
)

parameters.to.save <- c("R")

n.iter   <- 30000
n.burnin <- 10000
n.chains <- 3

mcmc.output_fixed <- nimbleMCMC(code = model_fixed,
                                constants = my.constants.fixed,
                                data = my.data,
                                monitors = parameters.to.save,
                                niter = n.iter,
                                nburnin = n.burnin,
                                nchains = n.chains,
                                WAIC = TRUE)

## Results of MCMC
# par(mar=c(1,1,1,1))
# MCMCsummary(object = mcmc.output_fixed$samples, round = 2, params = "R")
# MCMCplot(object = mcmc.output_fixed$samples, 
#          params = 'R')
# MCMCtrace(object = mcmc.output_fixed$samples,
#           pdf = FALSE, # no export to PDF
#           ind = TRUE, # separate density lines per chain
#           params = "R")

## calculate test MSE, MAE
library(coda)

samps_fixed <- rbind(
  as.matrix(mcmc.output_fixed$samples$chain1),
  as.matrix(mcmc.output_fixed$samples$chain2),   
  as.matrix(mcmc.output_fixed$samples$chain3)   
)

head(colnames(samps_fixed), 30)

R_cols <- grep("^R\\[", colnames(samps_fixed))
R_post <- samps_fixed[, R_cols, drop = FALSE]
R_post_test <- R_post[, ID_train %in% ID_test, drop = FALSE]

ahat = mean(a_est)
bhat = mean(b_est)
lambda_hat = exp(XX_train[ID_train %in% ID_test, ]%*%beta_est)
mu_hat = exp(XX_train[ID_train %in% ID_test, ]%*%alpha_est)
R_hat = colMeans(R_post[, ID_train %in% ID_test])
Rb_hat = colMeans( (R_post[, ID_train %in% ID_test])^(bhat) )
Rb1_hat = colMeans( (R_post[, ID_train %in% ID_test])^(bhat+1) )

Yhat = Rb_hat * lambda_hat 
Shat = Rb1_hat * lambda_hat * mu_hat * ahat

MSE_N <- mean((Yhat - Y_test)^2)
MSE_S <- mean((Shat - S_test)^2)

MAE_N <- mean(abs(Yhat - Y_test))
MAE_S <- mean(abs(Shat - S_test))

c(MSE_N, MSE_S, MAE_N, MAE_S)


# 5. Test posterior predictive log-likelihood #################################
N_test_vec <- as.integer(Y_test)
S_test_vec <- as.numeric(S_test)

logSumExp <- function(x) {
  m <- max(x)
  m + log(sum(exp(x - m)))
}
logMeanExp <- function(logx) {
  logSumExp(logx) - log(length(logx))
}
rowLogSumExp <- function(mat) {
  m <- apply(mat, 1, max)
  m + log(rowSums(exp(mat - m)))
}

## log predictive density of N
pred_pmf_N_test <- function(N_test, R_post_test, Lambda, b) {
  
  N_test  <- as.integer(N_test)
  Lambda  <- as.numeric(Lambda)
  b       <- as.numeric(b)
  
  n_obs   <- length(N_test)
  out_log <- rep(NA_real_, n_obs)
  
  for (i in seq_len(n_obs)) {
    R_i   <- as.numeric(R_post_test[, i])
    lamR  <- pmax(Lambda[i] * (R_i ^ b), .Machine$double.xmin)
    log_p <- dpois(N_test[i], lambda = lamR, log = TRUE)
    out_log[i] <- logMeanExp(log_p)
  }
  
  list(
    pred      = exp(out_log),
    logpred   = out_log,
    lpd_total = sum(out_log, na.rm = TRUE)
  )
}

resN <- pred_pmf_N_test(
  N_test      = N_test_vec,
  R_post_test = R_post_test,
  Lambda      = lambda_hat,
  b           = bhat
)
resN$lpd_total

## log predictive density of S
pred_density_S_test <- function(S_test, R_post_test, Lambda, Mu, a, b, Nmax) {
  
  S_test <- as.numeric(S_test)
  Lambda <- as.numeric(Lambda)
  Mu     <- as.numeric(Mu)
  a      <- as.numeric(a)
  b      <- as.numeric(b)
  
  n_obs   <- length(S_test)
  out_log <- rep(NA_real_, n_obs)
  
  n_vec       <- 1:Nmax
  log_fact    <- lfactorial(n_vec)
  shapes      <- a * n_vec
  lgam_shapes <- lgamma(shapes)
  
  for (i in seq_len(n_obs)) {
    
    R_i   <- as.numeric(R_post_test[, i])
    R_i_b <- R_i ^ b
    
    ## Mean of N | R is Lambda * R^b
    lamR <- pmax(Lambda[i] * R_i_b, .Machine$double.xmin)
    
    ## S = 0  => P(S=0|H) = E_R[P(N=0|R)] = E_R[exp(-Lambda * R^b)]
    if (S_test[i] == 0) {
      out_log[i] <- logMeanExp(-lamR)
      next
    }
    
    s <- S_test[i]
    
    ## S | N,R => scale = Mu * R
    theta <- pmax(Mu[i] * R_i, .Machine$double.xmin)
    log_theta <- log(theta)
    log_lamR  <- log(lamR)
    
    ## log Pois(n | Lambda * R^b), draw x Nmax
    log_pois <- tcrossprod(log_lamR, n_vec) - lamR
    log_pois <- sweep(log_pois, 2, log_fact, "-")
    
    ## Common part of log[ Pois * Gamma ]
    base <- log_pois - tcrossprod(log_theta, shapes)
    base <- sweep(base, 2, lgam_shapes, "-")
    
    add <- (shapes - 1) * log(s)
    log_comp <- sweep(base, 2, add, "+")
    log_comp <- sweep(log_comp, 1, s / theta, "-")
    
    ## For each posterior draw, sum over n = 1, ..., Nmax
    log_mix_draw <- rowLogSumExp(log_comp)
    
    ## Average over posterior draws
    out_log[i] <- logMeanExp(log_mix_draw)
  }
  
  list(
    pred      = exp(out_log),
    logpred   = out_log,
    lpd_total = sum(out_log, na.rm = TRUE)
  )
}

resS <- pred_density_S_test(
  S_test      = S_test_vec,
  R_post_test = R_post_test,
  Lambda      = lambda_hat,
  Mu          = mu_hat,
  a           = ahat,
  b           = bhat,
  Nmax        = 100
)
resS$lpd_total
mean(resS$logpred)

out_df_N <- data.frame(
  N_test  = N_test_vec,
  pred    = resN$pred,
  logpred = resN$logpred
)

out_df_S <- data.frame(
  S_test  = S_test_vec,
  pred    = resS$pred,
  logpred = resS$logpred
)

head(out_df_N)
head(out_df_S)

# hist(resN$pred)
# hist(resS$pred)
# plot(out_df_S$S_test, out_df_S$pred)
# hist(out_df_S$pred[out_df_S$S_test == 0])




# ###### save results ######
# model4_results <- list(
#   beta_est   = beta_est,    # length 8
#   alpha_est  = alpha_est,   # length 8
#   a_est      = a_est,  
#   sigma_est  = sigma_est,
#   b_est      = b_est,
#   lambda_hat = lambda_hat,  # test 253x1
#   mu_hat     = mu_hat,      # test 253x1
#   ahat       = ahat,
#   bhat       = bhat,     
#   R_post     = R_post,      # train 60000x409
#   R_post_test= R_post_test, # test 60000x253
#   R_hat      = R_hat,       # test 253
#   Rb_hat     = Rb_hat,      # test 253
#   Rb1_hat    = Rb1_hat,     # test 253
#   Yhat       = Yhat,        # test 253
#   Shat       = Shat,        # test 253
#   resN       = resN,        # log predictive density of N
#   resS       = resS         # log predictive density of S
# )
# 
# saveRDS(model4_results, file = "model4_results.rds", compress = "xz")


