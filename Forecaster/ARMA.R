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
############## Forecasting Routine for ARMA models #############################
################################################################################

set.seed(seed)

ARMA.func <- function(y){
  # Create helper variables
  
  # Create time horizon for forecasting
  Tq <- seq(3, T, 3)
  a <- c(26, 1)
  b <- Tq[length(Tq) - 1]
  
  times_start <- Tq[length(Tq) - 100]
  times_end <- Tq[length(Tq) - 1]
  times <- seq(times_start, times_end, 3)
  
  TT <- length(times)
  
  # Naive mean forecast
  naive_fcst <- c()
  for(i in times){
    naive_fcst <- c(naive_fcst, mean(na.omit(y[seq(3, i - del[1]/10, 3)])))
  }
  naive_fcst <- ts(naive_fcst,  frequency=4)
  naive_fe <- ts(y[times] - naive_fcst,
                 start = a,
                 frequency = 4)
  
  ## Naive mean FE measures
  feval_naive <- c(mean(naive_fe), mean(abs(naive_fe)), sqrt(mean(naive_fe^2)), max(abs(naive_fe)))
  round(feval_naive, 4)
  
  # AR and ARMA forecsats
  ar1_onestep <- FBM(T, 1)
  arma_onestep <- FBM(T, 1)
  
  # Create a cluster of cores to use parellelisation
  core.max <- 80
  cl <- makeCluster(min(parallel::detectCores(logical = FALSE), core.max))
  registerDoSNOW(cl)
  
  # setting up a progress bar
  pb <- txtProgressBar(max = TT, style = 3)
  progress <- function(n) setTxtProgressBar(pb, n)
  opts <- list(progress = progress)
  
  # parallised looping
  foreach (ii = times, .packages = (.packages()), .options.snow = opts, .errorhandling = 'pass') %dopar% {
    y_window <- ts(na.omit(y[seq(3, ii - del[1]/10, 3)]), frequency = 4)
    ar1_fit <- arima(y_window, c(1,0,0))
    ar1_onestep[ii, ] <- forecast(ar1_fit, h = 3)$mean[1]
    arma_fit <- auto.arima(y_window, ic = "aic")
    arma_onestep[ii, ] <-  forecast(arma_fit, h = 3)$mean[1]
  }
  
  # Close progressbar
  close(pb)
  
  # Stop the clustering
  stopCluster(cl)
  
  ar1_onestep <- ar1_onestep[times, ]
  arma_onestep <- arma_onestep[times, ]
  
  ## AR FE and measures
  ar1_onestep <- ts(na.omit(ar1_onestep), frequency=4)
  arma_onestep <- ts(na.omit(arma_onestep), frequency=4)
  ar1_fe_one <- ts(y[times] - ar1_onestep,
                   start = time(X_ts)[a/3],
                   frequency = 4)
  
  feval_ar1_onestep <- c(mean(ar1_fe_one), mean(abs(ar1_fe_one)), sqrt(mean(ar1_fe_one^2)), max(abs(ar1_fe_one)))
  round(feval_ar1_onestep, 4)
  
  ## ARMA FE and measures
  arma_fe_one <- ts(y[times] - arma_onestep,
                    start = time(X_ts)[a/3],
                    frequency = 4)
  feval_arma_onestep <- c(mean(arma_fe_one), mean(abs(arma_fe_one)), sqrt(mean(arma_fe_one^2)), max(abs(arma_fe_one)))
  round(feval_arma_onestep, 4)
  
  compare_table <- data.frame(round(rbind(feval_naive, feval_ar1_onestep, feval_arma_onestep), 4))
  
  return(compare_table)
}

