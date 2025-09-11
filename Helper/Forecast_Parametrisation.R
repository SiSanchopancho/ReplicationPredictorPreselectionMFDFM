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
#### Forecasting parametrisations ##############################################
################################################################################

# ARMA Benchmarks

## Clean data
source("./Helper/ARMA_Data_Clean_Simul.R")
y <- ARMA_Data_Clean_Simul.func(X_ts)

## Calculate forecasts
source("./Forecaster/ARMA.R")
ARMA_benchmark <- ARMA.func(y)

RMSE[1:3, param_ind] <- ARMA_benchmark[, 3]
rownames(RMSE)[1:3] <- c("Naive", "AR", "ARMA")

# Oracle DFM

setwd("./Forecaster")
source('../Helper/ORACLE_Data_Clean.R')
FC <- 'ODFM'
source("./DFM.R")
setwd('../')

RMSE[4, param_ind] <- fe_results[3]
rownames(RMSE)[4] <- c("ODFM")

# Crowded DFM

setwd("./Forecaster")
source('../Helper/CROWDED_TP_Data_Clean.R')
FC <- 'CDFM'
source("./DFM.R")
setwd('../')

RMSE[5, param_ind] <- fe_results[3]
rownames(RMSE)[5] <- c("CDFM")

# Data Driven TP DFM specifications (Rolling variable selection)

criterion <- 'CV' # There is also the possibility to use information criteria. In general, we found that these perform considerably worse to CV.
names_list <- matrix(NaN, dim(X_Dirty)[2], T)
result_ind <- 14
specification <- 'Data Driven'
for(aggregator in c('MM', 'SS')){
  for(ML in c('elnet', 'LARS-EN')){
    
    setwd("./Forecaster")
    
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
    names_list <- FBM(dim(X_Dirty)[2], T)
    bug_counter <- FBM(T, 1)
    
    source('../Helper/CROWDED_TP_Data_Clean.R')
    
    # Create a cluster of cores to use parellelisation
    core.max <- 80
    cl <-  makeCluster(min(parallel::detectCores(logical = FALSE), core.max))
    registerDoSNOW(cl)
    
    if(ML %in% "LARS-EN"){
      # Assign the compiled lars function to each worker sequentially to circumvent race condition
      for (i in seq_along(cl)) {
        clusterEvalQ(cl[i], {
          library(Rcpp)
          cpp   <- normalizePath(file.path("../Helper","LarsAlgorithm.cpp"))
          Rcpp::sourceCpp(cpp, rebuild = FALSE, cacheDir = "../Helper/.rcppcache")
          TRUE
        })
      }
    }
    
    # setting up a progress bar
    pb <- txtProgressBar(max = TT, style = 3)
    progress <- function(n) setTxtProgressBar(pb, n)
    opts <- list(progress = progress)
    # Parellel looping
    foreach (ii = times, .packages = (.packages()), .options.snow = opts, .errorhandling = 'pass', .export = ls(globalenv())[-which(ls(globalenv()) == "lars")]) %dopar% {
      set.seed(seed)
      source("../Helper/MF_Data_Handling.R", local = TRUE)
      source("../Helper/Targeting_Step.R", local = TRUE)
    }
    # Close progressbar
    close(pb)
    # Stop the clustering
    stopCluster(cl)
    
    names_sel_li <- list()
    for(i in 1:length(times)){
      names_sel_li[[i]] <- paste0('X', na.omit(names_list[, times[i]]))
    }
    print(names_sel_li[1])
    
    source("./TP_DFM.R")
    setwd('../')
    
    # Sacing the results
    result_ind <- result_ind + 1
    
    current_model_name <- paste0(ifelse(aggregator %in% 'MM', 'A-', 'S-'),
                                 ifelse(ML %in% 'elnet', 'CD-', 'LE-'),
                                 'TPN',
                                 ' (RVS)')
    
    RMSE[result_ind, param_ind] <- fe[3]
    rownames(RMSE)[result_ind] <- current_model_name
    
  }
}

# Fixed TP DFM specifications (Rolling variable selection)

ii <- times[1]
names_list <- matrix(NaN, dim(X_Dirty)[2], T)
result_ind <- 18
specification <- 'Fixed'
for(aggregator in c('MM', 'SS')){
  setwd("./Forecaster")
  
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
  names_list <- FBM(dim(X_Dirty)[2], T)
  bug_counter <- FBM(T, 1)
  
  source('../Helper/CROWDED_TP_Data_Clean.R')
  
  # Create a cluster of cores to use parellelisation
  core.max <- 80
  cl <-  makeCluster(min(parallel::detectCores(logical = FALSE), core.max))
  registerDoSNOW(cl)
  
  # setting up a progress bar
  pb <- txtProgressBar(max = TT, style = 3)
  progress <- function(n) setTxtProgressBar(pb, n)
  opts <- list(progress = progress)
  # Parellel looping
  foreach (ii = times, .packages = (.packages()), .options.snow = opts, .errorhandling = 'pass', .export = ls(globalenv())) %dopar% {
    # for(ii in times){
    set.seed(seed)
    source("../Helper/MF_Data_Handling.R", local = TRUE)
    source("../Helper/Targeting_Step.R", local = TRUE)
  }
  # Close progressbar
  close(pb)
  # Stop the clustering
  stopCluster(cl)
  
  names_sel_li <- list()
  for(i in 1:TT){
    names_sel_li[[i]] <- paste0('X', na.omit(names_list[, times[i]]))
  }
  print(names_sel_li[1])
  source("./TP_DFM.R")
  setwd('../')
  
  # Sacing the results
  result_ind <- result_ind + 1
  
  current_model_name <- paste0(ifelse(aggregator %in% 'MM', 'A-', 'S-'),
                               'F-',
                               'TPN',
                               ' (RVS)')
  
  RMSE[result_ind, param_ind] <- fe[3]
  rownames(RMSE)[result_ind] <- current_model_name
}

# TPN DFM specifications (Rolling variable selection)

ii <- times[1]
names_list <- matrix(NaN, dim(X_Dirty)[2], T)
result_ind <- 20
for(aggregator in c('MM', 'SS')){
  setwd("./Forecaster")
  
  source('../Helper/CROWDED_TP_Data_Clean.R')
  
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
  names_list <- FBM(dim(X_Dirty)[2], T)
  bug_counter <- FBM(T, 1)
  
  # Create a cluster of cores to use parellelisation
  core.max <- 80
  cl <-  makeCluster(min(parallel::detectCores(logical = FALSE), core.max))
  registerDoSNOW(cl)
  
  # setting up a progress bar
  pb <- txtProgressBar(max = TT, style = 3)
  progress <- function(n) setTxtProgressBar(pb, n)
  opts <- list(progress = progress)
  
  # parallised looping
  round_1_selection <- foreach (ii = times, .packages = (.packages()), .options.snow = opts, .errorhandling = 'pass', .export = ls(globalenv())) %dopar% {
    source("../Helper/MF_Data_Handling.R", local = TRUE)
    source("../Helper/TPN_Targeting_Step.R", local = TRUE)
  }
  
  # Close progressbar
  close(pb)
  
  # Stop the clustering
  stopCluster(cl)
  
  names_sel_li <- list()
  for(i in 1:length(times)){
    names_sel_li[[i]] <- paste0('X', na.omit(names_list[, times[i]]))
  }
  print(names_sel_li[1])
  
  source("./TP_DFM.R")
  setwd('../')
  
  # Sacing the results
  result_ind <- result_ind + 1
  
  current_model_name <- paste0(ifelse(aggregator %in% 'MM', 'A-', 'S-'),
                               'N-',
                               'TPN',
                               ' (RVS)')
  
  RMSE[result_ind, param_ind] <- fe[3]
  rownames(RMSE)[result_ind] <- current_model_name

}

