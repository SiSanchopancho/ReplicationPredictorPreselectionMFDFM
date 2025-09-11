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
############## Date-time routines ##############################################
############## These functions are modified versions of their respective #######
############## counterparts from the nowcasting package, as those appear #######
############## not to work properly. ###########################################
################################################################################

qtr2month <- function (x, reference_month = 3, interpolation = FALSE) 
{
  if (!reference_month %in% c(1, 2, 3)) {
    stop("The reference_month should be 1,2 or 3")
  }
  if (!is.ts(x)) {
    stop("x should be a ts object")
  }
  if (!is.null(dim(x))) {
    stop("x should be a single ts object")
  }
  data_q <- zoo::as.Date(x)
  data_m <- seq(data_q[1], data_q[length(data_q)], by = "months")
  out_x <- ts(rep(NA, length(data_m)), start = as.numeric(c(lubridate::year(data_q[1]),
                                                            substr(data_q[1], 6, 7))), frequency = 12)
  out_x[data_m %in% data_q] <- x
  if (reference_month %in% c(2, 3)) {
    out_x <- stats::lag(out_x, -(reference_month - 1))
    data_q <- zoo::as.Date(out_x)
    data_m <- seq(data_q[1], data_q[length(data_q)], by = "months")
  }
  if (interpolation) {
    xout <- zoo::as.yearmon(data_m)
    out_x <- stats::approx(out_x, xout = xout, method = "linear")
    out_x <- ts(out_x$y, start = out_x$x[1], end = out_x$x[length(out_x$x)], 
                frequency = 12)
  }
  return(out_x)
}

# New month2qtr function
month2qtr <- function (x, reference_month = 3) {
  if (!reference_month %in% c(1, 2, 3, "mean")) {
    stop("The reference_month should be either 1,2 or 3 or \"mean\"")
  }
  data <- zoo::as.Date(x)
  ano_inicial <- as.numeric(lubridate::year(data[1]))
  meses <- lubridate::month(data)
  if (reference_month == "mean") {
    data2 <- xts::xts(x, order.by = data)
    data3 <- xts::apply.quarterly(data2, mean)
    x.tri <- ts(data3, start = c(lubridate::year(index(data3))[1], 
                                 lubridate::quarter(index(data3))[1]), frequency = 4)
  }else {
    months <- c(reference_month, 3 + reference_month, 6 + 
                  reference_month, 9 + reference_month)
    months <- paste0(0, months)
    months <- substr(months, nchar(months) - 1, nchar(months))
    
    meses <- paste0(0, meses)
    meses <- substr(meses, nchar(meses) - 1, nchar(meses))
    
    ultimo_tri <- meses %in% months
    tri <- which(months == meses[which(ultimo_tri)[1]])
    x.tri <- ts(data.frame(x)[ultimo_tri, ], start = c(ano_inicial, 
                                                       tri), frequency = 4)
  }
  return(x.tri)
}

assignInNamespace('qtr2month', qtr2month, ns = 'nowcasting')
assignInNamespace('month2qtr', month2qtr, ns = 'nowcasting')
