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
#### Wrapper for the parametrisation of DGPIV with low SNR #####################
################################################################################

load('../Helper/Lambda_do_not_execute/R.RData')
source("../Helper/DGP_simulator.R")

true_data <- Data_simulator.function(T = T, # Time Dimension
                                     N = N_tot/(1 + nir), # Number of parameters
                                     m = 0.25, # Fraction of quarterly observations (only if quarterfy == TRUE)
                                     nir = nir, # irrelevant parameters as fraction of relevant parameters
                                     mir = 0.25, # Fraction of quarterly observations of irrelevant parameters (only if quarterfy == TRUE)
                                     seed = seed,
                                     FMtype = 'VARMA',
                                     mu_u = rep(0, N_tot), # VARMA error mean vector
                                     sigma_u = diag(0.005 * 5, N_tot) %*% R[1:N_tot, 1:N_tot] %*% diag(0.005 * 5, N_tot) # VARMA error variance-covariance matrix
)

X_ts <- ts(true_data[[1]], frequency = 12)
X_ir_ts <- ts(true_data[[2]], frequency = 12)

frequency <- c(rep(4, floor(m*N)), rep(12, (N - floor(m*N))),
               rep(4, floor(mir*Nir)), rep(12, (Nir - floor(mir*Nir))))
tran <- rep(0, N_tot)
del <- c(30, rep(0, N_tot - 1))
