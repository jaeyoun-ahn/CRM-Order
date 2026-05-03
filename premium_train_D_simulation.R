source("data_final.R")
library(nimble)

# 1. data load
## model5 results load
results <- readRDS("model5_results.rds")
beta_est   <- results$beta_est
alpha_est  <- results$alpha_est
a_est      <- results$a_est
sigma1_est <- results$sigma1_est
sigma2_est <- results$sigma2_est
rho_est    <- results$rho_est

## model load
set.seed(101)
model_fixed <- readRDS("model_fixed.rds")

## model5 posterior R load
R1_post <- results$R1_post
R2_post <- results$R2_post

## R_eps load
load("eps_results.RData")
head(R1_post.eps) 
head(R2_post.eps)

## train row prediction
lambda_hat_tr = exp(XX_train%*%beta_est)
mu_hat_tr = exp(XX_train%*%alpha_est)

rep_i <- dim(R1_post)[1]
user_i <- dim(R1_post)[2]

## org data based results 
Shat_cal <- matrix(NA, nrow = rep_i, ncol = length(ID_train))
Nhat_sim <- matrix(NA, nrow = rep_i, ncol = length(ID_train))
Shat_sim <- matrix(NA, nrow = rep_i, ncol = length(ID_train))

## eps data based results
Shat_cal_eps <- matrix(NA, nrow = rep_i, ncol = length(ID_train))
Nhat_sim_eps <- matrix(NA, nrow = rep_i, ncol = length(ID_train))
Shat_sim_eps <- matrix(NA, nrow = rep_i, ncol = length(ID_train))


# 2. simulation
set.seed(101)
n_samp <- nrow(R1_post)
n_sim  <- rep_i * 10
mean_S <- mean(S_train_long$y_obs)

Shat_sim_d_0   <- numeric(length(ID_train))
Shat_sim_d_0_5 <- numeric(length(ID_train))
Shat_sim_d_1  <- numeric(length(ID_train))
Shat_sim_d_1_5 <- numeric(length(ID_train))
Shat_sim_d_2  <- numeric(length(ID_train))

Shat_sim_d_0_eps   <- numeric(length(ID_train))
Shat_sim_d_0_5_eps <- numeric(length(ID_train))
Shat_sim_d_1_eps  <- numeric(length(ID_train))
Shat_sim_d_1_5_eps <- numeric(length(ID_train))
Shat_sim_d_2_eps  <- numeric(length(ID_train))

for(j in 1:length(ID_train)){
  # org data calculation
  Shat_cal[,j] <- a_est * lambda_hat_tr[j] * mu_hat_tr[j] * R1_post[,j] * R2_post[,j]
  
  lambda_vec <- rep(lambda_hat_tr[j] * R1_post[,j], length.out = n_sim)
  scale_vec  <- rep(mu_hat_tr[j] * R2_post[,j], length.out = n_sim)
  Nhat_sim <- rpois(n_sim, lambda_vec)
  Shat_sim <- rgamma(n_sim, shape = a_est * Nhat_sim, scale = scale_vec)
  
  # deductible
  Shat_sim_d_0[j] <- mean(Shat_sim)
  Shat_sim_d_0_5[j] <- mean(pmax((Shat_sim - 0.5*mean_S), 0)  )
  Shat_sim_d_1[j] <- mean(pmax((Shat_sim - 1*mean_S), 0)  )
  Shat_sim_d_1_5[j] <- mean(pmax((Shat_sim - 1.5*mean_S), 0) )
  Shat_sim_d_2[j] <- mean(pmax((Shat_sim - 2*mean_S) ,0) )


  # eps data calculation
  Shat_cal_eps[,j] <- a_est * lambda_hat_tr[j] * mu_hat_tr[j] *R1_post.eps[,j]*R2_post.eps[,j]
  
  lambda_vec_eps <- rep(lambda_hat_tr[j] * R1_post.eps[,j], length.out = n_sim)
  scale_vec_eps  <- rep(mu_hat_tr[j] *R2_post.eps[,j], length.out = n_sim)
  
  Nhat_sim_eps <- rpois(n_sim, lambda_vec_eps)
  Shat_sim_eps <- rgamma(n_sim, shape = a_est * Nhat_sim_eps, scale = scale_vec_eps)
  
  # deductible
  Shat_sim_d_0_eps[j] <- mean(Shat_sim_eps)
  Shat_sim_d_0_5_eps[j] <- mean(pmax((Shat_sim_eps - 0.5*mean_S), 0) ) 
  Shat_sim_d_1_eps[j] <- mean(pmax((Shat_sim_eps - 1*mean_S), 0 ) )
  Shat_sim_d_1_5_eps[j] <- mean(pmax((Shat_sim_eps - 1.5*mean_S), 0) )
  Shat_sim_d_2_eps[j] <- mean(pmax((Shat_sim_eps - 2*mean_S), 0 ) )
  
  }

## org data results
head(Shat_cal)
dim(Shat_cal)
head(Shat_sim_d_0)
length(Shat_sim_d_0)

## eps data results 
head(Shat_cal_eps)
dim(Shat_cal_eps)
head(Shat_sim_d_0_eps)
length(Shat_sim_d_0_eps)


# 3. results data frame
est_data_tr <- data.frame(ID = ID_train, 
                          Shat_org = colMeans(Shat_cal), 
                          Shat_eps = colMeans(Shat_cal_eps) ) 
 
## sim: org data (deductible)
est_data_d <- data.frame(d_0 = Shat_sim_d_0)
est_data_d$d_0_5 <- Shat_sim_d_0_5
est_data_d$d_1 <- Shat_sim_d_1
est_data_d$d_1_5 <- Shat_sim_d_1_5
est_data_d$d_2 <- Shat_sim_d_2
head(est_data_d, 10)

## eps data (deductible)
est_data_d$d_0_eps <- Shat_sim_d_0_eps
est_data_d$d_0_5_eps <- Shat_sim_d_0_5_eps
est_data_d$d_1_eps <- Shat_sim_d_1_eps
est_data_d$d_1_5_eps <- Shat_sim_d_1_5_eps
est_data_d$d_2_eps <- Shat_sim_d_2_eps
head(est_data_d, 10)


# 4. credibility order calculation
## result (original)
rows_S_gt_Shat <- est_data_tr[ est_data_tr$Shat_org > est_data_tr$Shat_eps, ]
n_S_gt_Shat <- sum(est_data_tr$Shat_org > est_data_tr$Shat_eps)
percent_S_gt_Shat <- mean(est_data_tr$Shat_org > est_data_tr$Shat_eps) * 100
list(
  rows = rows_S_gt_Shat,
  count = n_S_gt_Shat,
  percent = percent_S_gt_Shat,
  ind = which(est_data_tr$Shat_org > est_data_tr$Shat_eps)
)
rows_S_gt_Shat

## result (d = 0)
rows_S_d_0 <- est_data_d[est_data_d$d_0 > est_data_d$d_0_eps, ]
n_S_Shat_d_0 <- sum(est_data_d$d_0 > est_data_d$d_0_eps)
percent_Shat_d_0 <- mean(est_data_d$d_0 > est_data_d$d_0_eps) * 100
list(
  rows = rows_S_d_0[, c("d_0", "d_0_eps")],
  count = n_S_Shat_d_0,
  percent = percent_Shat_d_0,
  ind = which(est_data_d$d_0 > est_data_d$d_0_eps)
)
rows_S_d_0[, c("d_0", "d_0_eps")]

## result (d = 0.5)
rows_S_d_0_5 <- est_data_d[est_data_d$d_0_5 > est_data_d$d_0_5_eps, ]
n_S_Shat_d_0_5 <- sum(est_data_d$d_0_5 > est_data_d$d_0_5_eps)
percent_Shat_d_0_5 <- mean(est_data_d$d_0_5 > est_data_d$d_0_5_eps) * 100
list(
  rows = rows_S_d_0_5[, c("d_0_5", "d_0_5_eps")],
  count = n_S_Shat_d_0_5,
  percent = percent_Shat_d_0_5,
  ind = which(est_data_d$d_0_5 > est_data_d$d_0_5_eps)
)
rows_S_d_0_5

## result (d = 1)
rows_S_d_1 <- est_data_d[est_data_d$d_1 > est_data_d$d_1_eps, ]
n_S_Shat_d_1 <- sum(est_data_d$d_1 > est_data_d$d_1_eps)
percent_Shat_d_1 <- mean(est_data_d$d_1 > est_data_d$d_1_eps) * 100
list(
  rows = rows_S_d_1[, c("d_1", "d_1_eps")],
  count = n_S_Shat_d_1,
  percent = percent_Shat_d_1,
  ind = which(est_data_d$d_1 > est_data_d$d_1_eps)
)
rows_S_d_1

## result (d = 1.5)
rows_S_d_1_5 <- est_data_d[est_data_d$d_1_5 > est_data_d$d_1_5_eps, ]
n_S_Shat_d_1_5 <- sum(est_data_d$d_1_5 > est_data_d$d_1_5_eps)
percent_Shat_d_1_5 <- mean(est_data_d$d_1_5 > est_data_d$d_1_5_eps) * 100
list(
  rows = rows_S_d_1_5[, c("d_1_5", "d_1_5_eps")],
  count = n_S_Shat_d_1_5,
  percent = percent_Shat_d_1_5,
  ind = which(est_data_d$d_1_5 > est_data_d$d_1_5_eps)
)
rows_S_d_1_5[, c("d_1_5", "d_1_5_eps")]

## result (d = 2)
rows_S_d_2 <- est_data_d[est_data_d$d_2 > est_data_d$d_2_eps, ]
n_S_Shat_d_2 <- sum(est_data_d$d_2 > est_data_d$d_2_eps)
percent_Shat_d_2 <- mean(est_data_d$d_2 > est_data_d$d_2_eps) * 100
list(
  rows = rows_S_d_2[, c("d_2", "d_2_eps")],
  count = n_S_Shat_d_2,
  percent = percent_Shat_d_2,
  ind = which(est_data_d$d_2 > est_data_d$d_2_eps)
)
rows_S_d_2[, c("d_2", "d_2_eps")]


