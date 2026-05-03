source("data_final.R")
library(nimble)
library(MCMCvis)

# 1. model5 results load
results <- readRDS("model5_results.rds")
p <- results$p
N_pos  <-  results$N_pos
posInd <-  results$posInd
id_long <- results$id_long
beta_est   <- results$beta_est
alpha_est  <- results$alpha_est
a_est      <- results$a_est
sigma1_est <- results$sigma1_est
sigma2_est <- results$sigma2_est
rho_est    <- results$rho_est

# 2. model load
set.seed(101)
model_fixed <- readRDS("model_fixed.rds")

# 3. MCMC simulate R1, R2
Num_longform  <- length(Y_train_new_long$y_obs)
Num_shortform <- max(id_long)

my.data.eps <- list(
  N = as.integer(Y_train_new_long$y_obs),
  S = as.numeric(S_train_new_long$y_obs)
)

my.constants.eps <- list(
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

parameters.to.save.eps <- c("R1", "R2")  

n.iter   <- 30000
n.burnin <- 10000
n.chains <- 3

mcmc.output.eps <- nimbleMCMC(
  code      = model_fixed,
  constants = my.constants.eps,
  data      = my.data.eps,
  monitors  = parameters.to.save.eps,
  niter     = n.iter,
  nburnin   = n.burnin,
  nchains   = n.chains
)


# 4. Results of MCMC

## summary & trace plot
# MCMCsummary(object=mcmc.output.eps, round=3, params=parameters.to.save.eps)
# MCMCtrace(object=mcmc.output.eps,
#           pdf=FALSE,
#           ind=TRUE,
#           params=parameters.to.save.eps)



## posterior R1, R2 sample matrix
library(coda)
samps_eps <- rbind(
  as.matrix(mcmc.output.eps$chain1),
  as.matrix(mcmc.output.eps$chain2),
  as.matrix(mcmc.output.eps$chain3)
)

## R1, R2 column
R1_cols.eps <- grep("^R1\\[", colnames(samps_eps))
R2_cols.eps <- grep("^R2\\[", colnames(samps_eps))
R1_post.eps <- samps_eps[, R1_cols.eps, drop = FALSE]
R2_post.eps <- samps_eps[, R2_cols.eps, drop = FALSE]


# # 5. save results
# save(R1_post.eps, R2_post.eps, file = "eps_results.RData")

