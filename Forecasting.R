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
#### Forecasting Exercise ######################################################
################################################################################

source("./Helper/Includes.R")

rm(list = ls())

setwd(dirname(getActiveDocumentContext()$path))

source('./Helper/helper_functions.R')

# Compile the cpp-backed lars algorithm

cpp <- "Helper/LarsAlgorithm.cpp"
cache <- normalizePath(".rcppcache", mustWork = FALSE)
dir.create(cache, showWarnings = FALSE)
Rcpp::sourceCpp(cpp, rebuild = TRUE, cacheDir = cache, showOutput = TRUE)


# Dummy matrix to store results

RMSE <- matrix(NaN, 23, 1)
colnames(RMSE) <- c("DGPI")
rownames(RMSE) <- rep('DUMMY', 23)

################################################################################
############## DGP I ###########################################################
################################################################################

############## N = 150, Nir = 50 ###############################################

# Final data parametrisation
setwd("./Variable_Generation")
seed <- 22102021
nir <- 1/3
N_tot <- 200
N <- N_tot/(1 + nir)
Nir <- N_tot - N
T <- 100*3 + 100*3 + 3
Nf <- 2
m <- 0.25
mir <- 0.25
DGP <- 'DFM'
param <- 'DGPI'

# Draw the data
source("./DGPI.R")

setwd('../')
source('./Helper/Parametrisation_Indicator.R')

# Forecasting
source('./Helper/Forecast_Parametrisation.R')

################################################################################
############## Clean up results #################################################
################################################################################


Results <- RMSE
for(i in 1:dim(Results)[2]){
  for(j in 1:dim(Results)[1]){
    if(j != 5){
      Results[j,i] <- Results[j,i]/Results[which(rownames(Results) %in% "CDFM"),i]
    }
  }
}

Results = round(Results, 3)

Results.tex = xtable(Results)

print.xtable(Results.tex, file = "simulaiton_results.txt")
