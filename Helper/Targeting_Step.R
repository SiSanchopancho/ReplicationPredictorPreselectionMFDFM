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
############## Targeting step for the "regular" approach #######################
################################################################################

set.seed(seed)

li <- list()
if(specification %in% 'Data Driven'){
  
  ############# Data Driven Specifications #####################################
  
  if(criterion %in% c('AIC', 'BIC')){
    
    ############# Use information criteria #########################################
    
    ## Create a grid of potential l_2 and alpha parameters
    lambda_2_cand <- c(lseq(log(10), log(1.001), 99), 0)
    alpha_candidate <- seq(0, 1, length.out = 100)
    candidates <- length(lambda_2_cand) - 1
    
    ############## Coordinate Descent ##############################################
    
    if(ML %in% 'elnet'){
      fit.li <- list()
      IC_min <- c()
      pb <- txtProgressBar(min = 0, max = candidates, style = 3)
      for(i in 0:candidates){
        
        #### Creating model matrics
        alpha <- alpha_candidate[i + 1]
        y_train <- X_qfied[, 1]
        x_train <- as.matrix(X_qfied[, -1])
        
        #### Fit lasso to transformed data
        fit <- glmnet(x_train,
                      y_train,
                      intercept = FALSE,
                      standardize = FALSE,
                      alpha = alpha)
        
        #### Calculate AIC
        tLL <- fit$nulldev - deviance(fit)
        k <- fit$df
        n <- fit$nobs
        AICc <- -tLL + 2*k
        
        #### Calculate BIC
        BIC <- -tLL + log(n) * k
        
        if(criterion %in% 'AIC'){
          ##### Select l_1 corresponding to lowest AIC model
          IC_min[i + 1] <- min(AICc)
          lambda <- fit$lambda[which.min(AICc)]
          fit.li[[i + 1]] <-  glmnet(x_train,
                                     y_train,
                                     alpha = 1,
                                     intercept = FALSE,
                                     standardize = FALSE,
                                     lambda = lambda)
          
        }else{
          ##### Select l_1 corresponding to lowest BIC model
          lambda = fit$lambda[which.min(BIC)]
          IC_min[i + 1] <- min(BIC)
          fit.li[[i + 1]] <-  glmnet(x_train,
                                     y_train,
                                     alpha = 1,
                                     intercept = FALSE,
                                     standardize = FALSE,
                                     lambda = lambda)
        }
        
        setTxtProgressBar(pb, i)
      }
      #### Extract names of model with lowest BIC/AIC
      ic_fit <- fit.li[[which.min(IC_min)]]
      names_temp <- rownames(coef(ic_fit))[which(coef(ic_fit) != 0)]
      names <- c()
      if(names_temp[1] %in% '(Intercept)'){
        names_temp <- names_temp[-1]
      }else{
        for(j in 1:length(names_temp)){
          names[j] <- strsplit(as.character(names_temp[j]), split = '.', fixed=TRUE)[[1]][1]
        }
      }
      names <- unique(na.omit(names))
      names_list[, ii] <- c(sort(which(colnames(X_Dirty) %in% names)),
                            rep(NaN, abs((length(names) - dim(X_Dirty)[2]))))
      
    }else if(ML %in% 'LARS-EN'){
      
      ############ LARS-EN #######################################################
      
      fit.li <- list()
      IC_min <- c()
      #### Construct model matrix and response
      pb <- txtProgressBar(min = 0, max = candidates, style = 3)
      for(i in 0:candidates){
        ##### Create training data
        x_train <- as.matrix(X_qfied[, -1])
        y_train <- as.matrix(X_qfied[, 1])
        lambda_2 <- lambda_2_cand[i + 1]
        
        ##### Compute the LARS fit
        beta <- lars(y_train, x_train, lambda_2, NULL, dim(X_qfied)[2] - 1, 10000) 
        rownames(beta) <- colnames(x_train)
        
        ##### Calculate RSS
        Y <- matrix(rep(y_train, dim(beta)[2]), length(y_train), dim(beta)[2])
        Y_hat <- x_train %*% beta
        sum_sq_error <- colSums((Y - Y_hat)^2)
        
        ##### Extract min AIC/BIC names
        if(criterion %in% 'AIC'){
          AICc <- dim(x_train)[1] * log(sum_sq_error) + 2 * colSums(beta == 0)
          IC_min [i + 1] <- min(AICc)
          fit.li[[i + 1]] <- beta[, which.min(AICc)]
          
        }else{
          BIC <- dim(x_train)[1] * log(sum_sq_error) + log(dim(x_train))[1] * colSums(beta == 0)
          IC_min [i + 1] <- min(BIC)
          fit.li[[i + 1]] <- beta[, which.min(BIC)]
        }
        setTxtProgressBar(pb, i)
      }
      #### Extract names of model with lowest BIC/AIC
      names_temp <- names(unlist(fit.li[[which.min(IC_min)]]))[which(fit.li[[which.min(IC_min)]] != 0)]
      names <- c()
      if(names_temp[1] %in% '(Intercept)'){
        names_temp <- names_temp[-1]
      }else{
        for(j in 1:length(names_temp)){
          names[j] <- strsplit(as.character(names_temp[j]), split = '.', fixed=TRUE)[[1]][1]
        }
      }
      names <- unique(na.omit(names))
      names_list[, ii] <- c(sort(which(colnames(X_Dirty) %in% names)),
                            rep(NaN, abs((length(names) - dim(X_Dirty)[2]))))
    }
  }else{
    
    ############# Cross Validation ###############################################
    
    if(ML %in% 'elnet'){
      
      ############## Coordinate Descent ##########################################
      
      # Short candidate set
      
      ## Set up alpha grid
      alpha_candidate <- seq(0, 1, length.out = 50)
      candidates <- length(alpha_candidate) - 1
      
      ## Set up initial number of observation for first time slice
      initial <- ((TTT - test_span)) - 10
      
      ## Dummy variables
      mse <- matrix(NaN, 100, length(initial:((TTT - test_span))))
      lambdas_sel <- matrix(0, candidates + 1, 2)
      
      ## Looping over the alpha values
      for(i in 0:candidates){
        
        ### Actual l_1 cross validation
        for(k in initial:((TTT - test_span))){
          # print(i)
          #### reparametrisation of the data
          alpha <- alpha_candidate[i + 1]
          y_train <- X_qfied[1:(k - 1), 1]
          x_train <- as.matrix(X_qfied[1:(k - 1), -1])
          
          #### construct model matrix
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
      }
      
      mse2 <- matrix(0, candidates + 1, length(((initial + TTT - test_span) + 1):(dim(X_qfied)[1] - 1)))
      for(i in 0:candidates){
        # print(i)
        ### Actual l_2 cross validation
        for(k in ((initial + TTT - test_span) + 1):(dim(X_qfied)[1] - 1)){
          
          #### reparametrisation of the data
          alpha <- lambdas_sel[i + 1, 2]
          window <- ((TTT - test_span) + 1):(k -1)
          y_train <- X_qfied[window, 1]
          x_train <- as.matrix(X_qfied[window, -1])
          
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
          
          lambda_1_cand <- lambdas_sel[i + 1, 1]
          
          #### Fit model for given l_2
          fit <- glmnet(x_train,
                        y_train,
                        intercept = FALSE,
                        standardize = FALSE,
                        lambda = lambda_1_cand,
                        alpha = alpha)
          
          beta <- coef(fit)
          
          mse2[i + 1, k - TTT - initial + test_span] <- as.vector(sqrt((y_test - predict.glmnet(fit, s = lambda_1_cand, x_test))^2))
        }
      }
      lambdas_cv <- lambdas_sel[which.min(rowMeans(mse2)), ]
      
      ### Extract the names using the full data set
      #### reparametrisation of the data
      
      x_train2 <- X_qfied[, ]
      y_train2 <- X_qfied[, 1]
      
      eraser <- c()
      for(na_ind in 1:dim(x_train2)[2]){
        if(sum(is.na(x_train2[, na_ind]))/dim(x_train2)[1] > 0.1){
          eraser[na_ind] <- na_ind
        }else if(sum(is.na(x_train2[, na_ind]))/dim(x_train2)[1] <= 0.1 && 
                 sum(is.na(x_train2[, na_ind]))/dim(x_train2)[1] > 0){
          x_train2[which(is.na(x_train2[, na_ind])), na_ind] <- median(x_train2[, na_ind], na.rm = TRUE)
        }
      }
      if(!is.null(eraser)){
        x_train2 <- x_train2[, -na.omit(eraser)]
      }
      
      
      #### construct model matrix and response
      x_train2 <- model.matrix(X1~., data.frame(x_train2[, ]))
      
      #### Fit the model with according penalties
      fit <- glmnet(x_train2,
                    y_train2,
                    lambda = lambdas_cv[1],
                    alpha = lambdas_cv[2],
                    standardize = FALSE,
                    intercept = FALSE)
      
      #### Save the names temporary and erase intercept if needed
      names_temp <- rownames(coef(fit))[which(coef(fit) != 0)]
      if(length(names_temp) <= 0){
        names_list[, ii] <- c(2:(dim(X_Dirty)[2]),
                              NaN)
      }else{
        names <- c()
        if(names_temp[1] %in% '(Intercept)'){
          names_temp <- names_temp[-1]
        }else{
          for(j in 1:length(names_temp)){
            names[j] <- strsplit(as.character(names_temp[j]), split = '.', fixed=TRUE)[[1]][1]
          }
        }
        names <- unique(na.omit(names))
        names_list[, ii] <- c(sort(which(colnames(X_Dirty) %in% names)),
                              rep(NaN, abs((length(names) - dim(X_Dirty)[2]))))
      }
      
    }else if(ML %in% 'LARS-EN'){
      
      ############## LARS-EN #####################################################
      
      # Short candidate length
      # lambda_2_cand <- c(0, 0.01, 0.1, 1, 10)
      if(1200 <= dim(X_qfied)[2]){
        lambda_2_cand <- c(lseq(log(10), log(1.0001), 49))
      }else{
        lambda_2_cand <- c(lseq(log(10), log(1.0001), 49), 0)
      }
      
      candidates <- length(lambda_2_cand) - 1
      
      ## Set up initial number of observation for first time slice
      initial <- ((TTT - test_span)) - 10
      
      ## Dummy variables
      mse <- matrix(NaN, 50 * min(dim(X_qfied)[2] - 1, (TTT - test_span) - 1),
                    length(initial:((TTT - test_span))) - 1)
      lambdas_sel <- matrix(0, candidates + 1, 2)
      
      ## Looping over the l_2 values
      
      for(i in 0:candidates){
        
        ### Actual l_1 cross validation
        for(k in initial:((TTT - test_span))){
          # print(i)
          #### construct training data of the data
          lambda_2 <- lambda_2_cand[i + 1]
          y_train <- as.matrix(X_qfied[1:(k - 1), 1])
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
          
          ##### Compute the LARS fit
          beta <- lars(y_train, x_train, ifelse(lambda_2 == 0, 1e-6, lambda_2), NULL, dim(X_qfied)[2] - 1, 10000) 
          rownames(beta) <- colnames(x_train)
          
          # Y_hat <- as.matrix(predict.enet(fit, x_test)$fit)
          Y_hat <- x_test %*% beta
          Y <- rep(y_test, length(Y_hat))
          
          mse[1:length(Y), k - initial] <- sqrt((Y - Y_hat)^2)
          
        }
        
        ### Collect the selected l_1 penalties and the according l_2 penalty
        lambdas_sel[i + 1, 1] <- which.min(rowMeans(mse, na.rm = TRUE))
        lambdas_sel[i + 1, 2] <- lambda_2
      }
      
      mse2 <- matrix(0, candidates  + 1, length(((initial + TTT - test_span) + 1):(dim(X_qfied)[1])))
      for(i in 0:candidates){
        # # print(i)
        ### Actual l_2 cross validation
        for(k in ((initial + TTT - test_span) + 1):(dim(X_qfied)[1])){
          #### construct training data of the data
          lambda_2 <- lambdas_sel[i + 1, 2]
          window <- ((TTT - test_span) + 1):(k - 1)
          y_train <- as.matrix(X_qfied[window, 1])
          x_train <- as.matrix(X_qfied[window, -1])
          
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

          ##### Compute the LARS fit
          beta <- lars(y_train, x_train, ifelse(lambda_2 == 0, 1e-6, lambda_2), NULL, NULL, lambdas_sel[i + 1, 1]) 
          rownames(beta) <- colnames(x_train)
          
          # Y_hat <- as.matrix(predict.enet(fit, x_test)$fit)
          Y_hat <- x_test %*% beta[, dim(beta)[2], drop = FALSE]
          Y <- rep(y_test, length(Y_hat))
          
          mse2[i + 1, k - TTT - initial + test_span] <- sqrt((Y - Y_hat)^2)
        }
      }
      lambdas_cv <- lambdas_sel[which.min(rowMeans(mse2, na.rm = TRUE)), ]
      
      ### Collect the selected l_1 penalties and the according l_2 penalty
      max_step <- lambdas_cv[1]
      # print(paste0(max_step, ' and i = ', i))
      if(max_step <= 1){
        names_list[, ii] <- c(2:(dim(X_Dirty)[2]),
                              NaN)
      }else{
        ### Extract the names using the full data set
        #### reparametrisation of the data
        y_train2 <- as.matrix(X_qfied[, 1])
        x_train2 <- as.matrix(X_qfied[, -1])
        
        eraser <- c()
        for(na_ind in 1:dim(x_train2)[2]){
          if(sum(is.na(x_train2[, na_ind]))/dim(x_train2)[1] > 0.1){
            eraser[na_ind] <- na_ind
          }else if(sum(is.na(x_train2[, na_ind]))/dim(x_train2)[1] <= 0.1 && 
                   sum(is.na(x_train2[, na_ind]))/dim(x_train2)[1] > 0){
            x_train2[which(is.na(x_train2[, na_ind])), na_ind] <- median(x_train2[, na_ind], na.rm = TRUE)
          }
        }
        if(!is.null(eraser)){
          x_train2 <- x_train2[, -na.omit(eraser)]
        }
        
        # Extract the names
        beta <- lars(y_train2, x_train2, lambdas_cv[2], NULL, NULL, lambdas_cv[1])
        rownames(beta) <- colnames(x_train2)
        
        names_temp <- colnames(x_train)[which(beta[, lambdas_cv[1]] != 0)]
        
        if(length(names_temp) <= 0){
          names_list[, ii] <- c(2:(dim(X_Dirty)[2]),
                                NaN)
        }else{
          names <- c()
          if(names_temp[1] %in% '(Intercept)'){
            names_temp <- names_temp[-1]
          }else{
            for(j in 1:length(names_temp)){
              names[j] <- strsplit(as.character(names_temp[j]), split = '.', fixed=TRUE)[[1]][1]
            }
          }
          names <- unique(na.omit(names))
          names_list[, ii] <- c(sort(which(colnames(X_Dirty) %in% names)),
                                rep(NaN, abs((length(names) - dim(X_Dirty)[2]))))
        }
        
      }
    }
  }
}else if(specification %in% 'Fixed'){
  
  ########### Fixed value specifications #######################################
  
  #### Construct model matrix and response
  ##### Create training data
  x_train <- as.matrix(X_qfied[, -1])
  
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
  
  y_train <- as.matrix(X_qfied[, 1])
  
  beta <- lars(y_train, x_train, 0.25, NULL, 30, 10000)
  
  names_temp <- colnames(x_train)[which(beta[, dim(beta)[2]] != 0)]
  
  if(length(names_temp) <= 0){
    names_list[, ii] <- c(2:(dim(X_Dirty)[2]),
                          NaN)
  }else{
    names <- c()
    if(names_temp[1] %in% '(Intercept)'){
      names_temp <- names_temp[-1]
    }else{
      for(j in 1:length(names_temp)){
        names[j] <- strsplit(as.character(names_temp[j]), split = '.', fixed=TRUE)[[1]][1]
      }
    }
    names <- unique(na.omit(names))
    names_list[, ii] <- c(sort(which(colnames(X_Dirty) %in% names)),
                          rep(NaN, abs((length(names) - dim(X_Dirty)[2]))))
  }
}

