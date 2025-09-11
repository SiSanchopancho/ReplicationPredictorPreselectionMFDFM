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
############## Forecasting routine for DFMs with variable selection ############
################################################################################

# Create matrices for extracting objects out of parallel loop
y_onestep_dfm <- FBM(T, 1)
y_twostep_dfm <- FBM(T, 1)
y_threestep_dfm <- FBM(T, 1)
y_fourstep_dfm <- FBM(T, 1)
ICR_chosen <- FBM(T, 1)
ICQ_chosen <- FBM(T, 1)
FE <- FBM(T, 1)
cor_ratio <- FBM(T, 1)
false_ratio <- FBM(T, 1)
bug_counter <- FBM(T, 1)

############# Pre-Processing the data for the nowcasting function ##############

# Create a cluster of cores to use parellelisation
core.max <- 80
cl <- makeCluster(min(parallel::detectCores(logical = FALSE), core.max))
registerDoSNOW(cl)

# setting up a progress bar
pb <- txtProgressBar(max = TT, style = 3)
progress <- function(n) setTxtProgressBar(pb, n)
opts <- list(progress = progress)

# parallised looping
pres <- foreach (ii = times, .packages = (.packages()), .options.snow = opts, .errorhandling = 'pass') %dopar% {
  set.seed(seed)
  
  # Load in helper functions
  source("../Helper/helper_functions.R")
  
  # Set start of nowcasting window
  start <- 1
  
  # Extract calculated names
  names <- names_sel_li[[which(times == ii)]]
  
  # Check whether more  quarterly then monthly variables have been selected
  # if so: Use all variables since targetind failed
  freq <- frequency[c(1, which(colnames(X_Dirty) %in% names))]
  
  infeasible <- sum(freq == 12) < 5
  
  if(length(names) <= 5 || infeasible){
    names <- colnames(X_Dirty)[-1]
    freq <- frequency
  }
  
  # Check whether more  quarterly then monthly variables have been selected
  # if so: Use all variables since targetind failed
  
  # Create in-sample data set
  is_dat <- ts(X_Dirty[start:(ii), c('X1', names)],
               start = time(X_Dirty)[start], frequency = 12)
  
  vintage_temp <- PRTDB(mts = is_dat, delay = del[c(1, which(colnames(X_Dirty) %in% names))],
                        vintage = last_of_month(as.Date(time(X_Dirty))[ii]))
  
  data_temp <- Bpanel(base = vintage_temp,
                      trans = tran[c(1, which(colnames(X_Dirty) %in% names))], NA.replace = TRUE, k.ma = 3,
                      na.prop = 0.9, aggregate = FALSE, h = 12)
  
  # Out-of-sample data
  oos_dat <- X_Dirty[ii, 'X1']
  
  # Check wether to use monthly or quarterly observations for estimation of r, q, and p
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
  
  
  list('data' = data_temp,
       'ICR' = ICR,
       'ICQ' = ICQ,
       'p' = p,
       'freq' = freq)
}

# Close progressbar
close(pb)

# Stop the clustering
stopCluster(cl)


############## Actual nowcasting step ##########################################


# Create a cluster of cores to use parellelisation
core.max <- 80
cl <- makeCluster(min(parallel::detectCores(logical = FALSE), core.max))
registerDoSNOW(cl)
clusterCall(cl, setwd, getwd())

# setting up a progress bar
pb <- txtProgressBar(max = TT, style = 3)
progress <- function(n) setTxtProgressBar(pb, n)
opts <- list(progress = progress)


# parallised looping
foreach (ii = times, .packages = (.packages()), .options.snow = opts, .errorhandling = 'pass') %dopar% {
  
  set.seed(seed)
  
  
  # Load in helper functions
  source("../Helper/helper_functions.R")
  
  # Set start of nowcasting window
  start <- 1
  
  # load in the current data set and parameters
  cur_pres <- pres[[which(times == ii)]]
  
  data_temp <- cur_pres$data
  ICR <- cur_pres$ICR
  ICQ <- cur_pres$ICQ
  p <- cur_pres$p
  
  # Out-of-sample data
  oos_dat <- X_Dirty[ii, 'X1']
  
  # Actual nowcasting
  ### check for potential error in nowcast
  timer <- withTimeout(pot_error <- try(now_temp <- nowcast(formula = X1 ~ ., data = data_temp,
                                                            r = ICR, q = ICQ, p = p,
                                                            method = '2s_agg', frequency = cur_pres$freq),
                                        silent = TRUE),
                       timeout = 300)
  
  failure <- class(pot_error) == 'try-error' || is.null(timer)
  
  ## Safety net
  if(failure == FALSE){
    
    ### Check for 2. Type error
    failure <- abs(na.omit(now_temp$yfcst[,3])[1]) > sqrt(var(na.omit(as.vector(X_Dirty[1:(ii - 3), 1])))) * 5  || sum(na.omit(now_temp$yfcst[,3])[1] == na.omit(now_temp$yfcst[,3])) == 5
    
    bug <- 0
    #### Check for second type error where the factor loadings are estimated as 0,
    #### infty, or whatever stupid
    #### Re-estimate nowcast if needed
    if(failure == TRUE){
      bug <- 1
      ICR_new <- ICR
      while(na.omit(now_temp$yfcst[,3])[1]/oos_dat > 1e+3){
        ICR_new <- ICR_new - 1
        bug <- bug + 1
        if(ICR_new == 1){
          ICQ_new <- 0
          p <- 1
          now_temp <- nowcast(formula =  ~ ., data = data_temp,
                              r = ICR_new, q = ICQ_new, p = 1,
                              method = '2s_agg', frequency = cur_pres$freq)
          break
        }else{
          #### Re-calculate optimal number of shocks and lags
          ICQ_new <- ICshocks(x = monthly_data_temp, r = ICR_new)$q_star
          p_new <- ICshocks(x = monthly_data_temp, r = ICR_new)$p
        }
        #### re-estimate the model using a lower number of shocks
        now_temp <- nowcast(formula =  ~ ., data = data_temp,
                            r = ICR_new, q = ICQ_new, p = p_new,
                            method = '2s_agg', frequency = cur_pres$freq)
      }
    }
    
    # Trim giant outlier nowcasts (these stem from a exploding filter in the nowcasting Kalman filter and smoother routine)
    if(abs(na.omit(now_temp$yfcst[,3])[1]) > sqrt(var(na.omit(as.vector(X_Dirty[1:(ii - 3), 1])))) * 5){
      # Export findings
      bug_counter[ii, ] <- NaN
      y_onestep_dfm[ii, ] <- NaN
      FE[ii, ] <- NaN
      ICR_chosen[ii, ] <- NaN
      ICQ_chosen[ii, ] <- NaN
    }else{# Export findings
      bug_counter[ii, ] <- bug
      y_onestep_dfm[ii, ] <- na.omit(now_temp$yfcst[,3])[1]
      nowcast.plot(now_temp)
      FE[ii, ] <- oos_dat - na.omit(now_temp$yfcst[,3])[1]
      ICR_chosen[ii, ] <- ICR
      ICQ_chosen[ii, ] <- ICQ
    }
    
  }else{
    # Export findings
    bug_counter[ii, ] <- NaN
    y_onestep_dfm[ii, ] <- NaN
    FE[ii, ] <- NaN
    ICR_chosen[ii, ] <- NaN
    ICQ_chosen[ii, ] <- NaN
  }
}

# # Close progressbar
close(pb)

# Stop the clustering
stopCluster(cl)

# Get nowcast time series
y_onestep_m1 <- ts(y_onestep_dfm[times, ], frequency = 4, start = )

# Extract forecasting errors
fe_m1 <- ts(FE[times, ], frequency = 4)

# FE measures
if(sum(is.na(fe_m1)) == 0){
  fe <- round(c(mean(fe_m1), mean(abs(fe_m1)), sqrt(mean(fe_m1^2)), max(abs(fe_m1)), 0), 4)
}else if(sum(is.na(fe_m1)) > 0 && sum(is.na(fe_m1)) <= 10){
  fe <- round(c(mean(fe_m1, na.rm = TRUE), mean(abs(fe_m1), na.rm = TRUE),
                sqrt(mean(fe_m1^2, na.rm = TRUE)), max(abs(fe_m1), na.rm = TRUE), 1), 4)
}else{
  fe <- round(c(mean(fe_m1, na.rm = TRUE), mean(abs(fe_m1), na.rm = TRUE),
                sqrt(mean(fe_m1^2, na.rm = TRUE)), max(abs(fe_m1), na.rm = TRUE), 2), 4)
}

# Additional statistics
FE <- FE[times, ]
ICR_chosen <- ICR_chosen[times, ]
ICQ_chosen <- ICQ_chosen[times, ]
cor_ratio <- cor_ratio[times, ]
false_ratio <- false_ratio[times, ]
bug <- bug_counter[times, ]