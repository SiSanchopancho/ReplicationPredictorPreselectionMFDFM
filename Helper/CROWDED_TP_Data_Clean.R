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
############## Data preparation routine for the complete data set ##############
################################################################################

# Concatenate relevant and irrelevant data sets
X_ts_dfm <- ts(merge.zoo(X_ts, X_ir_ts), frequency = 12)

# Rename the coloumns for convenience
for(i in 1:dim(X_ts_dfm)[2]){
  colnames(X_ts_dfm)[i] <- paste0('X', i)
}

# Set delay and frequency vector
delay <- c(30, rep(0, dim(X_ts_dfm)[2] - 1))
frequency <- c(rep(4, floor(m*N)), rep(12, (N - floor(m*N))),
               rep(4, floor(mir*Nir)), rep(12, (Nir - floor(mir*Nir))))

# X_Dirty <- data2
X_Dirty <- X_ts_dfm

# Create time horizon for nowcasting
Tq <- seq(3, T, 3)
a <- Tq[length(Tq) - 100]
b <- Tq[length(Tq) - 1]
times <- seq(a, b, 3)
TT <- length(times)