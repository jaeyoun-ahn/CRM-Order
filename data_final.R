source("repeated_data_management.R")

# 1. Inspect the data
head(data.train, 1)       #training data 
head(data.valid,1)        #test data
table(data.train$col.Cov.Idx) 
# n:frequency, s:aggregate loss, Type: one-hot encoding, col.Cov.Idx: 0,1,2
# id: PolicyNum
unique_policy = unique(data.train$PolicyNum)
n_pol = length(unique_policy)

# 2. train dataset
Y_train = matrix(NA, nrow=n_pol, ncol=5)
S_train = matrix(NA, nrow=n_pol, ncol=5)
ID_train = rep(NA, n_pol)
X_train = matrix(NA, nrow=n_pol, ncol=7)
Length_observed_train = rep(NA, n_pol)

for(i in 1:n_pol){
  temp_idx = which(unique_policy[i]== data.train$PolicyNum)
  year_idx = data.train$Year[temp_idx]-2005
  len_temp = length(temp_idx)
  for(t in 1:5){
  Y_train[i, year_idx] = c(data.train$n[temp_idx])
  S_train[i, year_idx] = c(data.train$s[temp_idx])
  #Y_train[i, 1:5] = c(data.train$n[temp_idx], rep(NA, 5-len_temp))
  }
  X_train[i, 1:6] = with(c(TypeCity[temp_idx[1]], TypeCounty[temp_idx[1]], TypeSchool[temp_idx[1]], 
                           TypeTown[temp_idx[1]], TypeVillage[temp_idx[1]], col.Cov.Idx[temp_idx[1]]), data=data.train)
  ID_train[i] = unique_policy[i]
  Length_observed_train[i] = len_temp
}

X_train <- as.data.frame(X_train, stringsAsFactors = FALSE)
colnames(X_train) <- c(
  "CityType",
  "CountyType",
  "SchoolType",
  "TownType",
  "VillageType",
  "OtherCov"
)
XX_train = model.matrix(~ CityType+CountyType+SchoolType+TownType+VillageType+factor(OtherCov), data=X_train)
head(XX_train)


# 3. test dataset
n_test = length(data.valid$PolicyNum)
X_test = matrix(NA, nrow=n_pol, ncol=6)
Y_test = rep(NA, nrow=n_test)
S_test = rep(NA, nrow=n_test)
ID_test = rep(NA, nrow=n_test)
i=100
which(data.valid$PolicyNum[i]== unique_policy)

for(i in 1:n_test){
  temp_idx = which(data.valid$PolicyNum[i]== unique_policy  )
  Y_test[i] = data.valid$n[i]
  S_test[i] = data.valid$s[i]
  ID_test[i] = unique_policy[temp_idx]
  X_test[i, 1:6] = with(c(TypeCity[i], TypeCounty[i], TypeSchool[i], 
                          TypeTown[i], TypeVillage[i], col.Cov.Idx[i]), data=data.valid)
}

X_test <- as.data.frame(X_test, stringsAsFactors = FALSE)
colnames(X_test) <- c(
  "CityType",
  "CountyType",
  "SchoolType",
  "TownType",
  "VillageType",
  "OtherCov"
)
XX_test = model.matrix(~ CityType+CountyType+SchoolType+TownType+VillageType+factor(OtherCov), data=X_test)
head(XX_test, 1)

# head(Y_train)
# head(XX_train)
# head(S_train)


# 4. data information index
IDX = !is.na(Y_train) # y=NA in train
num_obs = rowSums(!is.na(Y_train))
length(rowSums(!is.na(Y_train)) )
print(sum(rowSums(!is.na(Y_train))==rowSums(!is.na(S_train)))) # y=NA == s=NA
n = dim(Y_train)[1]
p = dim(XX_train)[2]
k = dim(XX_train)[2]

betaMean  <- rep(0, p)        
betaCov   <- diag(1, p)
dim(XX_train)

IDXint = matrix(NA, nrow=n, ncol=5)
for(i in 1:n){
  obsCols    <- which(IDX[i,])
  IDXint[i, 1:num_obs[i]] = obsCols
}
length(betaMean)
dim(betaCov)

# head(XX_train)
# head(Y_train)
# head(S_train)
# head(XX_test) 
# head(Y_test)
# head(S_test)


# 5. longform dataset
make_long2 <- function(Ymat, cast = c("integer", "numeric")) {
  stopifnot(is.matrix(Ymat))
  cast <- match.arg(cast)
  
  N <- nrow(Ymat); T <- ncol(Ymat)
  id <- rep(seq_len(N), each = T)
  y  <- as.vector(t(Ymat))     
  ok <- !is.na(y)              
  
  y_obs <- y[ok]
  if (cast == "integer") y_obs <- as.integer(y_obs)
  if (cast == "numeric") y_obs <- as.numeric(y_obs)
  
  list(
    y_obs = y_obs,
    id    = as.integer(id[ok]),
    nObs  = sum(ok),
    N     = N,
    T     = T
  )
}

Y_train_long <- make_long2(Y_train, cast = "integer")
S_train_long <- make_long2(S_train, cast = "numeric")
dim(Y_train)

Y_train_long$y_obs[1:20]
S_train_long$y_obs[1:20]

sum(Y_train_long$y_obs == 0)



# 6. new dataset: (n_5)+1, (S_5)+e w/ e=0.1
Y_train_new <- Y_train
S_train_new <- S_train

stopifnot(ncol(Y_train_new) >= 5, ncol(S_train_new) >= 5)

for (i in 1:nrow(Y_train_new)) { # for each row
  # Y_train_new
  idx_y <- which(!is.na(Y_train_new[i, ]))
  if (length(idx_y) > 0) {
    last_y <- max(idx_y)
    Y_train_new[i, last_y] <- Y_train_new[i, last_y] + 1
  }
  # S_train_new
  idx_s <- which(!is.na(S_train_new[i, ]))
  if (length(idx_s) > 0) {
    last_s <- max(idx_s)
    S_train_new[i, last_s] <- S_train_new[i, last_s] + 0.1
  }
}

## longform new dataset
Y_train_new_long <- make_long2(Y_train_new, cast = "integer")  
S_train_new_long <- make_long2(S_train_new, cast = "numeric")  
