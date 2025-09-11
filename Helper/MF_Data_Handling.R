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
############## Handling the mixed frequencies in the targeting step# ###########
################################################################################

set.seed(seed)

# Create starting point

start <- 1

############# Variable Handling ################################################

if(aggregator %in% 'MM'){
  
  
  ##############################################################################
  ############## Mariano-Murawasa approach #####################################
  ##############################################################################
  

  # temporary X_ts series
  ## the series ends at the last month for which a complete data vintage is available
  X_ts_temp_mm <- ts(X_Dirty[start:(ii - ceiling(max(del)/10)), ],
                     start = time(X_Dirty)[start], frequency = 12)
  
  ## separate quarterly and monthly data into separate data.frames
  ## create indicators
  q_ind <- which(frequency == 4)
  m_ind <- which(frequency == 12)
  X_ts_temp <- rbind(matrix(NaN, 2, dim(X_ts_temp_mm)[2]), X_ts_temp_mm)
  
  # create empty storage matrix
  X_qfied <- matrix(NaN, length(seq(5, dim(X_ts_temp)[1], 3)), dim(X_ts_temp_mm)[2])
  for(i in q_ind){
    X_qfied[, i] <- month2qtr(X_ts_temp_mm[, i])
  }
  
  # Creating pseudo quarterly variables from monthly variables
  for(n in m_ind){
    xq_n <- c()
    for(t in seq(5, dim(X_ts_temp)[1], 3)){
      xq_tn <- 1/3 * (X_ts_temp[t, n] + 2*X_ts_temp[t - 1, n] + 3*X_ts_temp[t - 2, n]
                      + 2*X_ts_temp[t - 3, n] + X_ts_temp[t - 4, n])
      xq_n <- c(xq_n, rep(xq_tn, 1))
    }
    X_qfied[, n] <- xq_n
  }
  X_qfied <- ts(scale(X_qfied[-1, ]), frequency = 4, start = c(1, 2))
  
  # Rename the coloumns for convenience
  for(i in 1:dim(X_qfied)[2]){
    colnames(X_qfied)[i] <- paste0('X', i)
  }
  
  TTT <- dim(X_qfied)[1]
  test_span <- ceiling(TTT*0.5)
  
}else if(aggregator %in% 'SS'){
  
  
  ###############################################################################
  ############## Skip-Sampling ##################################################
  ###############################################################################
  
  
  # temporary data series series
  ## the series ends at the last month for which a complete data vintage is available
  X_ts_temp <- ts(X_Dirty[start:(ii-ceiling(max(del)/10)), ],
                  start = time(X_Dirty)[start], frequency = 12)
  
  
  # Skip-Sampling
  ## Construct a date variable from first to last observation in the vintage
  DATE_tmp <- seq(as.Date(time(X_ts_temp))[1], as.Date(time(X_ts_temp))[dim(X_ts_temp)[1]],
                  by = 'month')
  
  DATE <- ceiling_date(DATE_tmp, "month") - 1
  
  ## separate quarterly and monthly data into separate data.frames
  ## create indicators
  q_ind <- which(frequency == 4)
  m_ind <- which(frequency == 12)
  
  ### quarterly data
  data_q_tmp <- as.data.frame(X_ts_temp[, q_ind], optional = T)
  data_q_tmp <- data.frame(DATE = DATE, data_q_tmp)
  if(dim(data_q_tmp)[2] == 2){colnames(data_q_tmp) <- c("DATE", "X1")}
  
  ### remove duplicate quarterly observations within quarter
  data_q_tmp <- data_q_tmp[which(month(DATE) %in% c(03, 06, 09, 12)), ]
  
  ### date of last available observation of gdp_bw in vintage
  lastdate_gdp_bw <- max(na.omit(data_q_tmp %>% dplyr::select(DATE, X1))$DATE)
  
  
  ### monthly data
  data_m_tmp <- as.data.frame(X_ts_temp[, m_ind])
  data_m_tmp <- data.frame(DATE = DATE, data_m_tmp)
  
  set_month <- data.frame(index = rep(NA, dim(data_m_tmp)[1]/3))
  
  ### Skip-sampling
  NN <- dim(data_m_tmp)[2]
  for(i in 2:NN) {
    
    x_tmp <- mls(data_m_tmp[, i], 0:2, 3)
    set_month <- data.frame(set_month, x_tmp)
    
    colnames(set_month)[(i + 2*(i-2)):(i + 2*(i-2) + 2)] <- c(paste0(colnames(data_m_tmp)[i], '.l.0'),
                                                              paste0(colnames(data_m_tmp)[i], '.l.1'),
                                                              paste0(colnames(data_m_tmp)[i], '.l.2'))
    
  }
  X_qfied <- ts(scale(data.frame(data_q_tmp, set_month[, -1])[, -1]), frequency = 4, start = c(1, 1))
  
  # Parameters for elastic net variable selection
  TTT <- dim(X_qfied)[1]
  test_span <- floor(TTT*0.5)
  
}