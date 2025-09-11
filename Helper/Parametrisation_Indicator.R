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
############## Wrapper for the indices for storing the results  ################
################################################################################

# Create coloumn indicator for saving of the results
if(param %in% 'DGPI'){
  if(nir == 1/3){
    param_ind <- 1
  }else if(nir == 1){
    param_ind <- 5
  }else{
    param_ind <- 9
  }
}else if(param %in% 'DGPII'){
  if(nir == 1/3){
    param_ind <- 2
  }else if(nir == 1){
    param_ind <- 6
  }else{
    param_ind <- 10
  }
}else if(param %in% 'DGPIII'){
  if(nir == 1/3){
    param_ind <- 3
  }else if(nir == 1){
    param_ind <- 7
  }else{
    param_ind <- 11
  }
}else if(param %in% 'DGPIV'){
  if(nir == 1/3){
    param_ind <- 4
  }else if(nir == 1){
    param_ind <- 8
  }else{
    param_ind <- 12
  }
}