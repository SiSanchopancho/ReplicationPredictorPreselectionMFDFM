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
############## Forecasting routine for DFMs w/o variable selection #############
################################################################################

# Create matrices for extracting objects out of parallel loop
y_onestep_dfm <- FBM(T, 1)
y_twostep_dfm <- FBM(T, 1)
y_threestep_dfm <- FBM(T, 1)
y_fourstep_dfm <- FBM(T, 1)
oracle_ICR_chosen <- FBM(T, 1)
oracle_ICQ_chosen <- FBM(T, 1)
FE <- FBM(T, 1)

# Create a cluster of cores to use parellelisation
core.max <- 80
cl <- makeCluster(min(parallel::detectCores(logical = FALSE), core.max))
registerDoSNOW(cl)

# Setting up a progress bar
pb <- txtProgressBar(max = TT, style = 3)
progress <- function(n) setTxtProgressBar(pb, n)
opts <- list(progress = progress)

# Parallel looping
foreach (i = times, .packages = (.packages()), .options.snow = opts, .errorhandling = 'pass') %dopar% {
  
  set.seed(seed)
  
  # Load in helper functions
  source("../Helper/helper_functions.R")
  
  # Set start of nowcasting window
  start <- 1
  
  # Create in-sample data set
  is_dat <- ts(X_Dirty[start:(i), ],
               start = time(X_Dirty)[start], frequency = 12)
  
  # Create out-of-sample data set
  oos_dat <- X_Dirty[i, 'X1']
  
  # Create vintage for nowcast()
  delayer <- del
  
  vintage_temp <- PRTDB(mts = is_dat, delay = delayer[1:dim(is_dat)[2]],
                        vintage = last_of_month(as.Date(time(X_Dirty))[i]))
  
  transer <- tran
  
  
  # Create pseudo jagged-edged data set
  data_temp <- Bpanel(base = vintage_temp,
                      trans = transer[1:dim(is_dat)[2]], NA.replace = TRUE, k.ma = 3,
                      na.prop = 0.9, aggregate = FALSE, h = 12)
  
  frequencer <- frequency[1:dim(is_dat)[2]]
  
  
  # Extract monthly data
  monthly_data_temp <- data_temp[, which(frequencer == 12)]
  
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
  
  # Actual nowcasting
  now_temp <- nowcast(formula = X1 ~ ., data = data_temp,
                      r = ICR, q = ICQ, p = p, 
                      method = '2s_agg',
                      frequency = frequencer)
  
  # Extract nowcast
  y_onestep_dfm[i, ] <- na.omit(now_temp$yfcst[,3])[1]
  
  # Calculate nowcasting error
  FE[i, ] <- oos_dat - na.omit(now_temp$yfcst[,3])[1]
  
  # Additional statistics
  oracle_ICR_chosen[i, ] <- ICR
  oracle_ICQ_chosen[i, ] <- ICQ
  
  NULL
}

# Stop progressbar
close(pb)

# Stop the clustering
stopCluster(cl)

# Extract nowcast vector
y_onestep_m1 <- ts(y_onestep_dfm[times, ], frequency = 4)

# extract quarterfied gdp_bw vector
X1 <- lapply(X_Dirty[, 'X1'], function(x) x[seq(3, length(x), 3)])
y <- ts(X1[[1]], frequency = 4)

# One-step ahead nowcastint error
fe_m1 <- ts(FE[times, ], frequency = 12)
FE <- FE[times, ]

# Nowcasting error measures
fe_results <- round(c(mean(fe_m1), mean(abs(fe_m1)), sqrt(mean(fe_m1^2)), max(abs(fe_m1))), 4)


