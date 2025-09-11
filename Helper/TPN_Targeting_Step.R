# SPDX-License-Identifier: GPL-3.0-or-later #
# 
# Copyright © 2025 Domenic Franjic
# 
# This file is part of ReplicationPredictorPreselectionMFDFM.
# 
# ReplicationPredictorPreselectionMFDFM is free software: you can redistribute
# it and/or modify it under the terms of the GNU General Public License as
# published by the Free Software Foundation, either version 3 of the License,
# or (at your option) any later version.
# 
# ReplicationPredictorPreselectionMFDFM is distributed in the hope that it
# will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
# of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with ReplicationPredictorPreselectionMFDFM. If not, see <https://www.gnu.org/licenses/>.


################################################################################
############## Targeting step for the nowcast vaidated models ##################
################################################################################

set.seed(seed)

############# First Selection Step using EN and CD #############################


# Parameters for elastic net variable selection
TTT <- dim(X_qfied)[1]
test_span <- floor(TTT*0)

# short candidates

alpha_candidate <- seq(0, 1, length.out = 50)

candidates <- length(alpha_candidate) - 1

## Set up initial number of observation for first time slice
initial <- TTT - 10

## Dummy variables
mse <- matrix(NaN, 100, length(initial:((TTT - test_span))))
lambdas_sel <- matrix(0, candidates + 1, 2)

names_li_cv <- list()

pb = txtProgressBar(min = 0, max = candidates + 1, initial = 0) 

## Looping over the l_2 values
for(i in 0:candidates){
  setTxtProgressBar(pb,i)
  ### Actual l_1 cross validation
  for(k in initial:((TTT - test_span))){
    #### reparametrisation of the data
    alpha <- alpha_candidate[i + 1]
    y_train <- X_qfied[1:(k - 1), 1]
    x_train <- as.matrix(X_qfied[1:(k - 1), -1])
    
    #### construct model matrix and response
    x_test <- as.numeric(c(X_qfied[k, -1]))
    y_test <- X_qfied[k, 'X1']
    
    #### Handling NaNs
    eraser <- c()
    for(na_ind in 1:dim(x_train)[2]){
      if(sum(is.na(x_train[, na_ind]))/dim(x_train)[1] > 0.1){
        eraser[na_ind] <- na_ind
      }else if(sum(is.na(x_train[, na_ind]))/dim(x_train)[1] <= 0.1 && 
               sum(is.na(x_train[, na_ind]))/dim(x_train)[1] > 0){
        x_train[which(is.na(x_train[, na_ind])), na_ind] <- median(x_train[, na_ind], na.rm = TRUE)
      }
    }
    
    if(!is.null(eraser)){
      x_train <- x_train[, -na.omit(eraser)]
      x_test <- x_test[-na.omit(eraser)]
    }
    
    if(sum(is.na(x_test)) != 0){
      x_train <- x_train[, -which(is.na(x_test))]
      x_test <- x_test[-which(is.na(x_test))]
    }
    
    ## Set up l_1 grid
    if(alpha != 0){
      l_max <- 1/(dim(x_train)[1]  * alpha) * max(abs(t(cbind(x_train[, ])) %*% y_train))
    }else{
      l_max <- 1/(dim(x_train)[1]  * 0.001) * max(abs(t(cbind(x_train[, ])) %*% y_train))
    }
    l_ratio <- ifelse(dim(x_train)[1] < dim(x_train)[2], 0.01, 1e-04)
    lambda_1_cand <- lseq(l_max, l_max * l_ratio, 100)
    
    #### Fit model for given l_2
    fit <- glmnet(x_train,
                  y_train,
                  intercept = FALSE,
                  standardize = FALSE,
                  lambda = lambda_1_cand,
                  alpha = alpha)
    
    beta <- coef(fit)
    
    for(l in 1:length(fit$lambda)){
      mse[l, k - initial] <- sqrt((y_test - predict.glmnet(fit, s = fit$lambda[l], x_test))^2)
    }
  }
  
  ### Collect the selected l_1 penalties and the according l_2 penalty
  lambdas_sel[i + 1, 1] <- lambda_1_cand[[which.min(rowMeans(mse, na.rm = TRUE))]]
  lambdas_sel[i + 1, 2] <- alpha
  
  k <- (dim(X_qfied)[1])
  
  #### reparametrisation of the data
  alpha <- lambdas_sel[i + 1, 2]
  y_train <- X_qfied[1:k, 1]
  x_train <- as.matrix(X_qfied[1:k, -1])
  
  #### Handling NaNs
  eraser <- c()
  for(na_ind in 1:dim(x_train)[2]){
    if(sum(is.na(x_train[, na_ind]))/dim(x_train)[1] > 0.1){
      eraser[na_ind] <- na_ind
    }else if(sum(is.na(x_train[, na_ind]))/dim(x_train)[1] <= 0.1 && 
             sum(is.na(x_train[, na_ind]))/dim(x_train)[1] > 0){
      x_train[which(is.na(x_train[, na_ind])), na_ind] <- median(x_train[, na_ind], na.rm = TRUE)
    }
  }
  
  if(!is.null(eraser)){
    x_train <- x_train[, -na.omit(eraser)]
  }
  
  lambda_1_cand <- lambdas_sel[i + 1, 1]
  
  #### Fit model for given l_2
  fit <- glmnet(x_train,
                y_train,
                intercept = FALSE,
                standardize = FALSE,
                lambda = lambda_1_cand,
                alpha = alpha)
  
  #### Extract the non-zero coefficient names
  names_temp <- rownames(coef(fit))[which(coef(fit) != 0)]
  if(names_temp[1] %in% '(Intercept)'){
    names_temp <- names_temp[-1]
  }
  names <- character(length(names_temp))
  if(length(names) <= 1){
    names <- colnames(X_Dirty)[-1]
  }else{
    for(jj in 1:length(names)){
      names[jj] <- strsplit(as.character(names_temp[jj]), split = '.', fixed=TRUE)[[1]][1]
    }
    names <- unique(names)
    
    # Check whether more  quarterly then monthly variables have been selected
    freq <- frequency[c(1, which(colnames(X_Dirty) %in% names))]
    
    infeasible <- sum(freq == 12) < 5
    
    if(length(names) <= 5 || infeasible){
      names <- colnames(X_Dirty)[-1]
    }
  }
  names_li_cv[[i + 1]] <- unique(names)
}
close(pb)
#### Only use the unique name combinations to improve computation costs
round_1_selection <- unique(names_li_cv)


############## Second Step selection using previous nowcast ####################


set.seed(seed)

start <- 1

test_span <- 0

cv <- c()

for(selected in 1:length(round_1_selection)){
  
  # Extract calculated names
  names <- round_1_selection[[selected]]
  
  # Check whether more  quarterly then monthly variables have been selected
  freq <- frequency[c(1, which(colnames(X_Dirty) %in% names))]
  
  infeasible <- sum(freq == 12) < 5
  
  if(length(names) <= 5 || infeasible){
    names <- colnames(X_Dirty)[-1]
  }
  
  # Create in-sample data set
  is_dat <- ts(X_Dirty[start:(ii - 3), c('X1', names)],
               start = time(X_Dirty)[start], freq = 12)
  
  vintage_temp <- PRTDB(mts = is_dat, delay = del[c(1, which(colnames(X_Dirty) %in% names))],
                        vintage = last_of_month(as.Date(time(X_Dirty))[ii - 3]))
  
  data_temp <- Bpanel(base = vintage_temp,
                      trans = tran[c(1, which(colnames(X_Dirty) %in% names))], NA.replace = TRUE, k.ma = 3,
                      na.prop = 0.9, aggregate = FALSE, h = 12)
  
  # Out-of-sample data
  oos_dat <- X_Dirty[ii - 3, 'X1']
  
  monthly_data_temp <- data_temp[, which(freq == 12)]
  
  # find r and q
  ## find optimal r values
  if(DGP %in% 'VARMA'){
    ICR <- 1
    ICQ <- 0
    p <- 1
  }else{
    ICR <- ICfactors(x = monthly_data_temp, rmax = min(floor(0.5*dim(data_temp)[2]), 5), type = 2)$r_star
    
    ## Check whether r = 1 and use q accordingly
    if(ICR == 1){
      
      ICQ <- 0
      p <- 1
      
    }else{
      
      ### Calculate optimal number of shocks
      shocks <- ICshocks(x = monthly_data_temp, r = ICR)
      ICQ <- shocks$q_star
      p <- shocks$p
    }
  }
  
  cur_pres <- list('data' = data_temp,
                   'ICR' = ICR,
                   'ICQ' = ICQ,
                   'p' = p,
                   'freq' = freq)
  
  
  
  data_temp <- cur_pres$data
  ICR <- cur_pres$ICR
  ICQ <- cur_pres$ICQ
  p <- cur_pres$p
  
  ### check for potential error in nowcast
  timer <- withTimeout(pot_error <- try(now_temp <- nowcast(formula = X1 ~ ., data = data_temp,
                                                            r = ICR, q = ICQ, p = p,
                                                            method = '2s_agg', frequency = cur_pres$freq),
                                        silent = TRUE),
                       timeout = 300)
  
  ### Safety net 1
  if(class(pot_error) == 'try-error' || is.null(timer)){
    cv[selected + 1] <- Inf
    print(cv[selected + 1])
  }else{
    
    cv[selected + 1] <- as.vector(sqrt((X_Dirty[ii - 3, 'X1'] - na.omit(now_temp$yfcst[, 3])[1])^2))
    print(cv[selected + 1])
  }
}

if(sum(cv == Inf, na.rm = TRUE) == length(cv)){
  names_list[, ii] <- c(sort(which(colnames(X_Dirty) %in% colnames(X_Dirty)))[-1], NaN)
}else{
  names <- names_li_cv[[which.min(cv)]]
  names_list[, ii] <- c(sort(which(colnames(X_Dirty) %in% names)),
                        rep(NaN, abs((length(names) - dim(X_Dirty)[2]))))
}


