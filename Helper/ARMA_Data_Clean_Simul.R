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
############## Data preparation for the ARMA forecasting routines ##############
################################################################################

ARMA_Data_Clean_Simul.func <- function(X_ts){
  # Rename the coloumns for convenience
  for(i in 1:dim(X_ts)[2]){
    colnames(X_ts)[i] <- paste0('X', i)
  }
  
  # Extract VOI vector
  X1 <- X_ts[, 'X1']
  y <- ts(X1, frequency = 12)
  
  return(y)
}