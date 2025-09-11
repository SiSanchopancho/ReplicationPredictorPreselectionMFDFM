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

library(rstudioapi)
library(xtable)
library(Rcpp)
library(RcppEigen)
library(tseries)
library(caret)
library(lubridate)
library(nowcasting)
library(stats)
library(glmnet)
library(xts)
library(dint)
library(forecast)
library(xtable)
library(doSNOW)
library(parallel)
library(MASS)
library(bigstatsr)
library(R.utils)
library(clusterGeneration)
library(pracma)
library(zoo)
library(midasr)
library(elasticnet)
library(emdbook)
library(foreach)

