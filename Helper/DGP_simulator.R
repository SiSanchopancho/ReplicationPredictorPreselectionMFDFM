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
############## Data simulation function ########################################
################################################################################

Data_simulator.function <- function(T = 250, # Time Dimension
                                    N = 50, # Number of variables
                                    m = 0.5, # Fraction of quarterly observations (only if quarterfy == TRUE)
                                    nir = 1, # irrelevant variables as fraction of relevant variables
                                    mir = 0.5, # Fraction of quarterly observations of irrelevant variables (only if quarterfy == TRUE)
                                    seed = 22102021,
                                    FMtype = 'Dynamic MA',
                                    # One of: 'Dynamic MA' (DFM with Factor MA process)
                                    #         'Dynamic AR' (DFM with Factor AR process)
                                    #         'Dynamic ARMA' (DFM with Factor ARMA process)
                                    #         'Static' (SFM with Factor correlation Matrix A)
                                    #         'VARMA' for VARMA(p,q), where P,q in {0, 1}
                                    Nf = 2, # Dimension of Dynamic Factors in MA/AR/ARMA process
                                    mu_epsilon = mu_epsilon, # Mean vector of factor process innovations
                                    sigma_epsilon = sigma_epsilon, # Variance matrix of factor process innovations
                                    Lambda = matrix(rbind(mvrnorm(NF * N * Nf, rep(0, NF), diag(1, NF, NF))), NF, Nf * N), # Factor loadings matrix
                                    Lambda_ir = matrix(rbind(mvrnorm(NF * N * Nf, rep(0, NF), diag(1, NF, NF))), NF, Nf * N), # Factor loadings matrix for irrelevant data
                                    NF = 3, # Dimension of dynamic factor in factor process
                                    mu_e = 0, # Mean of factor model innovations
                                    sigma_e = 1, # Variance of factor model innovations
                                    C = list(diag(c(0.2, 0.9, 0.2, 0.9))), # List of MA coeff. matrix (only for Dynamic MA or ARMA),
                                    MA_order = 1, # Order of the MA process (only for Dynamic MA or ARMA)
                                    A = list(diag(c(0.2, 0.9, 0.2, 0.9))), # List of AR coeff. matrix (only for Dynamic AR or ARMA)
                                    AR_order = 1, # Order of the AR process (only for Dynamic AR or ARMA),
                                    rank_S = NF - 2, # rank of the matrix S
                                    S = diag(c(runif(rank_S, 0.8, 1.2), rep(0, NF-rank_S))), # Diagonal rxr matrix of rank q (only for Static)
                                    S_ir = diag(c(runif(rank_S, 0.8, 1.2), rep(0, NF-rank_S))),
                                    A_static = diag(0.5, 2*NF), # Correlation matrix of static factors (only for Static) 
                                    quarterfy = TRUE, # Indicate whether to convert the first m*N observations into quarterly data
                                    ir_data = TRUE, # Indicator whether irrelevant factor data should be created
                                    p = 1, # AR order VARMA
                                    q = 1, # MA order VARMA
                                    Phi = NULL, # AR coeff matrix
                                    Psi = NULL, # MA coeff matrix
                                    mu_u = mu_u,# VARMA error mean vector
                                    sigma_u = sigma_u # VARMA error variance-covariance matrix
){
  
  source('../Helper/helper_functions.R')
  
  # Add 200 additional observations to weaken the dependence on the starting values
  T <- T + 240
  
  # Calculate number of irrelevant variables
  N_tot <- floor((1 + nir) * N)
  Nir <- N_tot - N
  
  if(FMtype %in% 'Dynamic MA'){
    # If observations will be quarterfied, two additional observations are needed to end up T observations
    if(quarterfy){
      T <- T + 2
    }
    
    if(length(C) != MA_order){
      # error check
      print(paste0('C must contain as many elements as the MA order. ERROR: length(C) = ', length(C), ' != ', MA_order, ' = MA_order'))
      
      return()
    }
    
    # set seed
    set.seed(seed)
    
    # Check whether irrelevant data should be created
    if(ir_data){
      ## Up the number of overall factors created
      factors <- 2*Nf
    }else{
      factors <- Nf
    }
    
    # Create factors
    ## Create empty dummies for factors
    f_0 <- rep(0, factors)
    f_t <- matrix(NaN, factors, T + 1 + MA_order + NF)
    
    ## Create random vector for innovations
    epsilon_t <- mvrnorm(T + 1 + MA_order + NF, mu_epsilon, sigma_epsilon)
    
    ## Create the fectors
    for(t in (1 + MA_order):(T + 1 + MA_order + NF)){
      f_t[, t] <- epsilon_t[t, ]
      for(tau in 1:MA_order){
        f_t[, t] <- f_t[, t] + C[[tau]] %*% epsilon_t[t - tau, ]
      }
    }
    f_t <- f_t[, -c(1:MA_order)]
    
    # Create simulated data in monthly frequency
    ## Create random matrix for factor loadings and random vector for innovations
    error <- mvrnorm(T + NF - 1, mu_e, sigma_e)
    e <- error[, 1:N]
    e_ir <- error[, (N+1):(N_tot)]
    
    ## Create empty dummy for dataset
    Xm <- matrix(NaN, T, N)
    Xm_ir <- matrix(NaN, T, Nir)
    
    ## Create the data matrix for RELEVANT observations
    for(n in 1:N){
      x_it <- c()
      
      Lambda_i <- t(cbind(Lambda[, (Nf * (n - 1) + 1):(Nf * n)], 
                          matrix(0, dim(Lambda[, (Nf * (n - 1) + 1):(Nf * n)])[1], dim(Lambda[, (Nf * (n - 1) + 1):(Nf * n)])[2])))
      
      for(t in NF:(T + NF - 1)){
        x_it_temp <- e[t, n]
        for(tau in 1:NF){
          x_it_temp <- x_it_temp + t(Lambda_i[, tau]) %*% matrix(f_t[, t - (tau - 1)], dim(f_t)[1], 1)
        }
        x_it <- c(x_it, x_it_temp)
      }
      Xm[, n] <- x_it
    }
    
    ## Create the data matrix for IRRELEVANT observations
    for(n in 1:Nir){
      x_it_ir <-c()
      Lambda_i_ir <- t(cbind(matrix(0, dim(Lambda_ir[, (Nf * (n - 1) + 1):(Nf * n)])[1], dim(Lambda_ir[, (Nf * (n - 1) + 1):(Nf * n)])[2]),
                             Lambda_ir[, (Nf * (n - 1) + 1):(Nf * n)]))
      
      for(t in NF:(T + NF - 1)){
        x_it_ir_temp <- e_ir[t, n]
        for(tau in 1:NF){
          x_it_ir_temp <- x_it_ir_temp + t(Lambda_i_ir[, tau]) %*% matrix(f_t[, t - (tau - 1)], dim(f_t)[1], 1)
        }
        x_it_ir <- c(x_it_ir, x_it_ir_temp)
      }
      Xm_ir[, n] <- x_it_ir
    }
    
  }else if(FMtype %in% 'Dynamic AR'){
    # If observations will be quarterfied, two additional observations are needed to end up T observations
    if(quarterfy){
      T <- T + 2
    }
    
    if(length(A) != AR_order){
      # error checker
      print(paste0('A must contain as many elements as the AR order. ERROR: length(A) = ', length(A), ' != ', AR_order, ' = AR_order'))
      
      return()
    }
    
    set.seed(seed)
    
    # Check whether irrlevant data should be created
    if(ir_data){
      ## Up the number ov overall factors created
      factors <- 2*Nf
    }else{
      factors <- Nf
    }
    
    # Create factors
    ## Create empty dummies for factors
    f_0 <- matrix(0, factors, AR_order)
    f_t <- matrix(NaN, factors, T + 1 + AR_order + NF)
    f_t[, 1:AR_order] <- f_0
    
    
    ## Create random vector for innovations
    epsilon_t <- mvrnorm(T + 1 + AR_order + NF, mu_epsilon, sigma_epsilon)
    
    ## Create the fectors
    ### Here: factors follow an AR process
    for(t in (1 + AR_order):(T + 1 + AR_order + NF)){
      f_t[, t] <- epsilon_t[t, ]
      for(tau in 1:AR_order){
        f_t[, t] <- f_t[, t] + A[[tau]] %*% f_t[, t - tau]
      }
    }
    f_t <- f_t[, -c(1:AR_order)]
    
    # Create simulated data in monthly frequency
    ## Create random matrix for factor loadings and random vector for innovations
    error <- mvrnorm(T + NF - 1, mu_e, sigma_e)
    e <- error[, 1:N]
    e_ir <- error[, (N+1):(N_tot)]
    
    ## Create empty dummy for dataset
    Xm <- matrix(NaN, T, N)
    Xm_ir <- matrix(NaN, T, Nir)
    
    ## Create the data matrix for relevant observations
    for(n in 1:N){
      x_it <- c()
      
      Lambda_i <- t(cbind(Lambda[, (Nf * (n - 1) + 1):(Nf * n)], 
                          matrix(0, dim(Lambda[, (Nf * (n - 1) + 1):(Nf * n)])[1], dim(Lambda[, (Nf * (n - 1) + 1):(Nf * n)])[2])))
      
      for(t in NF:(T + NF - 1)){
        x_it_temp <- e[t, n]
        for(tau in 1:NF){
          x_it_temp <- x_it_temp + t(Lambda_i[, tau]) %*% matrix(f_t[, t - (tau - 1)], dim(f_t)[1], 1)
        }
        x_it <- c(x_it, x_it_temp)
      }
      Xm[, n] <- x_it
    }
    
    ## Create the data matrix for irrelevant observations
    for(n in 1:Nir){
      x_it_ir <-c()
      Lambda_i_ir <- t(cbind(matrix(0, dim(Lambda_ir[, (Nf * (n - 1) + 1):(Nf * n)])[1], dim(Lambda_ir[, (Nf * (n - 1) + 1):(Nf * n)])[2]),
                             Lambda_ir[, (Nf * (n - 1) + 1):(Nf * n)]))
      
      for(t in NF:(T + NF - 1)){
        x_it_ir_temp <- e_ir[t, n]
        for(tau in 1:NF){
          x_it_ir_temp <- x_it_ir_temp + t(Lambda_i_ir[, tau]) %*% matrix(f_t[, t - (tau - 1)], dim(f_t)[1], 1)
        }
        x_it_ir <- c(x_it_ir, x_it_ir_temp)
      }
      Xm_ir[, n] <- x_it_ir
    }
    
  }else if(FMtype %in% 'Dynamic ARMA'){
    # If observations will be quarterfied, two additional observations are needed to end up T observations
    if(quarterfy){
      T <- T + 2
    }
    
    set.seed(seed)
    
    # Check whether irrlevant data should be created
    if(ir_data){
      ## Up the number ov overall factors created
      factors <- 2*Nf
    }else{
      factors <- Nf
    }
    
    # Create factors
    ## Create empty dummies for factors
    f_0 <- matrix(0, factors, AR_order + MA_order)
    f_t <- matrix(NaN, factors, T + 1 + MA_order + AR_order + NF)
    f_t[, 1:(AR_order + MA_order)] <- f_0
    
    ## Create random vector for innovations
    epsilon_t <- mvrnorm(T + 1 + MA_order + AR_order + NF, mu_epsilon, sigma_epsilon)
    
    ## Create the fectors
    ### Here: factors follow an ARMA process
    for(t in (1 + MA_order + AR_order):(T + 1 + MA_order + AR_order + NF)){
      f_t[, t] <- epsilon_t[t, ]
      for(tau in 1:MA_order){
        f_t[, t] <- f_t[, t] + C[[tau]] %*% epsilon_t[t - tau, ]
      }
      for(tau in 1:AR_order){
        f_t[, t] <- f_t[, t] + A[[tau]] %*% f_t[, t - tau]
      }
    }
    f_t <- f_t[, -c(1:(MA_order + AR_order))]
    
    # Create simulated data in monthly frequency
    ## Create random matrix for factor loadings and random vector for innovations
    error <- mvrnorm(T + NF - 1, mu_e, sigma_e)
    e <- error[, 1:N]
    e_ir <- error[, (N+1):(N_tot)]
    
    ## Create empty dummy for dataset
    Xm <- matrix(NaN, T, N)
    Xm_ir <- matrix(NaN, T, Nir)
    
    ## Create the data matrix for relevant observations
    for(n in 1:N){
      x_it <- c()
      
      Lambda_i <- t(cbind(Lambda[, (Nf * (n - 1) + 1):(Nf * n)], 
                          matrix(0, dim(Lambda[, (Nf * (n - 1) + 1):(Nf * n)])[1], dim(Lambda[, (Nf * (n - 1) + 1):(Nf * n)])[2])))
      
      for(t in NF:(T + NF - 1)){
        x_it_temp <- e[t, n]
        for(tau in 1:NF){
          x_it_temp <- x_it_temp + t(Lambda_i[, tau]) %*% matrix(f_t[, t - (tau - 1)], dim(f_t)[1], 1)
        }
        x_it <- c(x_it, x_it_temp)
      }
      Xm[, n] <- x_it
    }
    
    ## Create the data matrix for irrelevant observations
    for(n in 1:Nir){
      x_it_ir <-c()
      Lambda_i_ir <- t(cbind(matrix(0, dim(Lambda_ir[, (Nf * (n - 1) + 1):(Nf * n)])[1], dim(Lambda_ir[, (Nf * (n - 1) + 1):(Nf * n)])[2]),
                             Lambda_ir[, (Nf * (n - 1) + 1):(Nf * n)]))
      
      for(t in NF:(T + NF - 1)){
        x_it_ir_temp <- e_ir[t, n]
        for(tau in 1:NF){
          x_it_ir_temp <- x_it_ir_temp + t(Lambda_i_ir[, tau]) %*% matrix(f_t[, t - (tau - 1)], dim(f_t)[1], 1)
        }
        x_it_ir <- c(x_it_ir, x_it_ir_temp)
      }
      Xm_ir[, n] <- x_it_ir
    }
    
  }else if(FMtype %in% 'Static'){
    # if observations will be quaterfied two additional observations are added
    if(quarterfy){
      T <- T + 2
    }

    set.seed(seed)
    
    if(ir_data == TRUE){
      factors <- NF*2
    }else{
      factors <- NF
    }
    
    # Create factor process errors
    Gamma <- randortho(NF, 'orthonormal')
    Gamma_ir <- randortho(NF, 'orthonormal')
    v <- matrix(rnorm(NF * T, 0, 1), NF, T)
    u <- matrix(NaN, NF, T)
    v_ir <- matrix(rnorm(NF * T, 0, 1), NF, T)
    u_ir <- matrix(NaN, NF, T)
    for(t in 1:T){
      u[, t] <- Gamma %*% S %*% t(Gamma) %*% v[, t] 
      u_ir[, t] <- Gamma_ir %*% S_ir %*% t(Gamma_ir) %*% v_ir[, t] 
    }
    
    # Create dummy variables for factors
    F_0 <- rnorm(factors, 0, 1)
    F <- matrix(NaN, factors, T)
    F[, 1] <- F_0
    
    for(t in 2:T){
      F[1:NF, t] <- A_static[1:NF,1:NF] %*% F[1:NF, t - 1] + u[, t]
      F[(NF+1):(2*NF), t] <- A_static[1:NF,1:NF] %*% F[(NF+1):(2*NF), t - 1] + u_ir[, t]
    }
    
    # Create simulated data in monthly frequency
    ## Create random matrix for innovations
    error <- mvrnorm(T + NF - 1, mu_e, sigma_e)
    e <- error[, 1:N]
    e_ir <- error[, (N+1):(N_tot)]
    
    ## Create empty dummy for dataset
    Xm <- matrix(NaN, T, N)
    Xm_ir <- matrix(NaN, T, Nir)
    
    # Create relevant observations
    for(n in 1:N){
      x_it <- c()
      
      Lambda_i <- t(c(Lambda[, n], rep(0, length(Lambda[, n]))))
      
      for(t in 3:T){
        x_it[t] <- Lambda_i %*% matrix(F[, t], dim(F)[1], 1) + e[t, n]
      }
      Xm[, n] <- x_it
    }
    
    # Create irrelevant observations
    for(n in 1:Nir){
      x_it_ir <- c()
      Lambda_i_ir <- t(c(rep(0, length(Lambda_ir[, n])), Lambda_ir[, n]))
      
      for(t in 3:T){
        x_it_ir[t] <- Lambda_i_ir %*% matrix(F[, t], dim(F)[1], 1) + e_ir[t, n]
      }
      Xm_ir[, n] <- x_it_ir
    }
    
  }else if(FMtype %in% 'VARMA'){
    # if observations will be quaterfied two additional observations are added
    if(quarterfy){
      T <- T + 2
    }
    
    set.seed(seed)
    
    # Check whether irrelevant variables are supposed to be constructed additionally
    if(ir_data == TRUE){
      variables <- N_tot
    }else{
      variables <- N
    }
    
    # If one or both coefficient matrices are not supplied random stable and invertibles are created
    if(is.null(Phi)){
      Q <- matrix(runif(N^2), N, N)
      L <- diag(runif(N, 0.1, 0.8))
      Phi <- Q %*% L %*% solve(Q)
    }
    if(is.null(Psi)){
      Q <- matrix(runif(N^2, -0.5, 0.5), N, N)
      L <- diag(runif(N, 0.1, 0.8))
      Psi <- Q %*% L %*% solve(Q)
    }
    
    # The irrelvant coefficient matrices are alwaysy constructed here
    Q <- matrix(runif(Nir^2), Nir, Nir)
    L <- diag(runif(Nir, 0.1, 0.8))
    Phi_ir <- Q %*% L %*% solve(Q)
    
    Q <- matrix(runif(Nir^2), Nir, Nir)
    L <- diag(runif(Nir, 0.1, 0.8))
    Psi_ir <- Q %*% L %*% solve(Q)
    
    ## Create random vector for innovations
    u_t <- mvrnorm(T + 1 + p + q + variables, mu_u, sigma_u)
    
    # Create time series
    ## Create empty dummies for variables
    Xm <- matrix(0, length(1:N), T + 1 + p + q + N)
    Xm_ir <- matrix(0, length((N+1):(N_tot)), T + 1 + p + q + N)
    
    ## Create the time series itself
    for(t in (1 + p + q):(T + 1 + p + q + N)){
      Xm[, t] <- u_t[t, 1:N]
      Xm_ir[, t] <- u_t[t, (N+1):(N_tot)]
      for(tau in 1:q){
        ### Relevant observations
        Xm[, t] <- Xm[, t] + Psi %*% u_t[t - tau, 1:N]
        ### Irrelevant observations
        Xm_ir[, t] <- Xm_ir[, t] + Psi_ir %*% u_t[t - tau, (N+1):(N_tot)]
      }
      for(tau in 1:p){
        ### Relevant observations
        Xm[, t] <- Xm[, t] + Phi %*% Xm[, t - tau]
        ### Irrelevant observations
        Xm_ir[, t] <- Xm_ir[, t] + Phi_ir %*% Xm_ir[, t - tau]
      }
    }
    
    Xm <- t(Xm)
    Xm_ir <- t(Xm_ir)
    
  }
  
  if(quarterfy){
    
    # transform the series into time series
    Xm_ts <- ts(Xm, frequency = 12)
    Xm_ir_ts <- ts(Xm_ir, frequency = 12)
    
    # Creating "observed" relevant quarterly variables from monthy variables
    Xq <- matrix(NaN, length(seq(5, dim(Xm)[1], 3)), floor(m*N))
    for(n in 1:floor(m*N)){
      xq_n <- c()
      for(t in seq(5, dim(Xm)[1], 3)){
        xq_tn <- 1/3 * (Xm[t, n] + 2*Xm[t - 1, n] + 3*Xm[t - 2, n]
                        + 2*Xm[t - 3, n] + Xm[t - 4, n])
        xq_n <- c(xq_n, rep(xq_tn, 1))
      }
      Xq[, n] <- xq_n
    }
    Xq_ts <- ts(Xq, frequency = 4)
    
    # Creating "observed" quarterly variables from monthy variables
    Xq_ir <- matrix(NaN, length(seq(5, dim(Xm_ir)[1], 3)), floor(mir*Nir))
    for(n in 1:floor(mir*Nir)){
      xq_ir_n <- c()
      for(t in seq(5, dim(Xm_ir)[1], 3)){
        xq_ir_tn <- 1/3 * (Xm_ir[t, n] + 2*Xm_ir[t - 1, n] + 3*Xm_ir[t - 2, n]
                           + 2*Xm_ir[t - 3, n] + Xm_ir[t - 4, n])
        xq_ir_n <- c(xq_ir_n, rep(xq_ir_tn, 1)) 
      }
      Xq_ir[, n] <- xq_ir_n
    }
    Xq_ir_ts <- ts(Xq_ir, frequency = 4)
    
    # Combine the two variables into one data set for the relevant observations
    ## Turn quarterly observations into monthly data matrix
    Xqm_ts <- qtr2month(Xq_ts[, 1])
    for(i in 2:dim(Xq_ts)[2]){
      Xqm_ts <- zoo::merge.zoo(Xqm_ts, qtr2month(Xq_ts[, i]))
    }
    colnames(Xqm_ts) <- colnames(Xm)[1:floor(m*N)]
    
    # Combine the two variables into one data set
    ## Turn quarterly observations into monthly data matrix
    Xqm_ir_ts <- qtr2month(Xq_ir_ts[, 1])
    for(i in 2:dim(Xq_ir_ts)[2]){
      Xqm_ir_ts <- zoo::merge.zoo(Xqm_ir_ts, qtr2month(Xq_ir_ts[, i]))
    }
    colnames(Xqm_ir_ts) <- colnames(Xm_ir)[1:floor(mir*Nir)]
    
    ## Merge "observed" monthly and quarterly data into one
    X <- zoo::merge.zoo(Xqm_ts, Xm_ts[, -c(1:floor(m*N))])
    X_ir <- zoo::merge.zoo(Xqm_ir_ts, Xm_ir_ts[, -c(1:floor(mir*Nir))])
    
    # Rename the coloumns for convenience
    for(i in 1:dim(X)[2]){
      colnames(X)[i] <- paste0('x', i)
    }
    for(i in 1:dim(X_ir)[2]){
      colnames(X_ir)[i] <- paste0('x_ir', i)
    }
    
    return(list(ts(X[-c(1:240, (dim(X)[1]-1):dim(X)[1]), ], frequency = 12),
                ts(X_ir[-c(1:240, (dim(X_ir)[1]-1):dim(X_ir)[1]), ], frequency = 12)))
  }else{
    X <- ts(Xm, frequency = 12)
    X_ir <- ts(Xm_ir, frequency = 12)
    
    # Rename the coloumns for convenience
    for(i in 1:dim(X)[2]){
      colnames(X)[i] <- paste0('x', i)
    }
    for(i in 1:dim(X_ir)[2]){
      colnames(X_ir)[i] <- paste0('x_ir', i)
    }
    
    return(list(ts(X[-c(1:240, (dim(X)[1]-1):dim(X)[1]), ], frequency = 12),
                ts(X_ir[-c(1:240, (dim(X_ir)[1]-1):dim(X_ir)[1]), ], frequency = 12)))
  }
}
