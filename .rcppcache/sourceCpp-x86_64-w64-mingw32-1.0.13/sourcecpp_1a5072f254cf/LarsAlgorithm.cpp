/* SPDX-License-Identifier: GPL-3.0-or-later */
/*
 * Copyright © 2025 Domenic Franjic
 *
 * This file is part of ReplicationPredictorPreselectionMFDFM.
 *
 * ReplicationPredictorPreselectionMFDFM is free software: you can redistribute
 * it and/or modify it under the terms of the GNU General Public License as
 * published by the Free Software Foundation, either version 3 of the License,
 * or (at your option) any later version.

 * ReplicationPredictorPreselectionMFDFM is distributed in the hope that it
 * will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
 * of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.

 * You should have received a copy of the GNU General Public License
 * along with ReplicationPredictorPreselectionMFDFM. If not, see <https://www.gnu.org/licenses/>.
 */

// [[Rcpp::depends(RcppEigen)]]
// [[Rcpp::plugins(cpp17)]]
#include <RcppEigen.h>
#include <cmath>
#include <cfloat>
#include <climits>
#include <iostream>
#include <limits.h>

/* Remove row from matrix in-place */
void removeRow(Eigen::MatrixXd& X, const int& t, const bool& conservative = true)
{
  int T = static_cast<int>(X.rows()) - 1;
  int N = static_cast<int>(X.cols());
  if (t < T)
  {
    X.block(t, 0, T - t, N) = X.block(t + 1, 0, T - t, N).eval();
  }
  if (conservative)
  {
    X.row(T).setZero();
  }
  else
  {
    X.conservativeResize(T, N);
  }
  
};

/* Remove row from matrix in-place*/
void removeCol(Eigen::MatrixXd& X, const int& n, const bool& conservative = true)
{
  int T = static_cast<int>(X.rows());
  int N = static_cast<int>(X.cols()) - 1;
  if (n < N)
  {
    X.block(0, n, T, N - n) = X.block(0, n + 1, T, N - n).eval();
  }
  if (conservative)
  {
    X.col(N).setZero();
  }
  else
  {
    X.conservativeResize(T, N);
  }
};

/* Updating the Cholesky decomposition of the Gram matrix */
/* Source:
 - Normal Splines. (2019, February 25). Algorithms for updating the Cholesky factorization. Normal Splines Blog. (https://normalsplines.blogspot.com/2019/02/algorithms-for-updating-cholesky.html)
 */
void cholUpdate(
    Eigen::MatrixXd& L, // Lower triangular of the CD that is outh to be updated
    const Eigen::VectorXd& c, // Column of the data matrix as a vector that is added or removed to or from the data matrix
    const Eigen::MatrixXd& X, // Old data matrix (without the new column)
    const int& index, // Index of the column that has been removed from the old data matrix (-1 in case of upgrade)
    const double& l2 // l2 value of the elastic net problem
)
{
  
  /* Dummies */
  
  // Integers
  const int N = X.cols() + 1;
  
  //Vectors
  Eigen::VectorXd e = Eigen::VectorXd::Zero(N);
  
  //Matrices
  Eigen::MatrixXd XT_c = (1 / (1 + l2)) * (X.transpose() * c);
  
  // Calculated the updated lower triangular
  if (N == 2)
  {
    e(0) = XT_c(0, 0) / L(0, 0);
  }
  else
  {
    e.head(N - 1) = L.topLeftCorner(N - 1, N - 1).triangularView<Eigen::Lower>().solve(XT_c);
  }
  
  e(N - 1) = std::sqrt((1 / (1 + l2) * (c.transpose() * c + l2)) - (e.head(N - 1).transpose() * e.head(N - 1))(0, 0));
  L.col(N - 1).head(N - 1) = Eigen::VectorXd::Zero(N - 1);
  L.row(N - 1).head(N) = e;
  
  return;
};

/* Downdating the Cholesky decomposition of the Gram matrix */
/* Source:
 - Normal Splines. (2019, February 25). Algorithms for updating the Cholesky factorization. Normal Splines Blog. (https://normalsplines.blogspot.com/2019/02/algorithms-for-updating-cholesky.html)
 */
void cholDowndate(
    Eigen::MatrixXd& L, // Lower triangular of the CD that is outh to be updated
    const Eigen::VectorXd& c, // Column of the data matrix as a vector that is added or removed to or from the data matrix
    const Eigen::MatrixXd& X, // Old data matrix (without the new column)
    const int& index, // Index of the column that has been removed from the old data matrix (-1 in case of upgrade)
    const double& l2 // l2 value of the elastic net problem
)
{
  
  /* Dummies */
  
  // Integers
  int NN = X.cols();
  
  // Reals
  double b = 1.0;
  
  // Vectors
  Eigen::VectorXd l = L(Eigen::seq(index + 1, NN), index);
  
  //Remove the corresponding rows and columns of L
  removeRow(L, index);
  removeCol(L, index);
  Eigen::MatrixXd L_DL = L.block(index, index, NN - index, NN - index);
  int M = L_DL.cols();
  Eigen::VectorXd omega = l;
  
  // Update L recursively
  for (int m = 0; m < M; ++m)
  {
    
    double l_mm = std::sqrt(std::pow(L_DL(m, m), 2) + (1 / b) * std::pow(omega(m), 2));
    double gamma = std::pow(L_DL(m, m), 2) * b + std::pow(omega(m), 2);
    omega.tail(M - m - 1) -= (omega(m) / L_DL(m, m)) * L_DL.col(m).tail(M - m - 1);
    L(Eigen::seq(index + m + 1, index + M - 1), index + m) = (l_mm / L_DL(m, m)) * L_DL(Eigen::seq(m + 1, M - 1), m) + omega.tail(M - m - 1) * ((l_mm * omega(m)) / gamma);
    L(index + m, index + m) = l_mm;
    b += (std::pow(omega(m), 2) / std::pow(L_DL(m, m), 2));
    
  }
  
  return;
};

/* LARS Algorithmus */
/* Sources:
 - Zou, H., Hastie, T., & Zou, M. H. (2016). Package ‘elasticnet’.
 - Efron, B., Hastie, T., Johnstone, I., & Tibshirani, R. (2004). Least angle regression.
 - Zou, H., & Hastie, T. (2005). Regularization and variable selection via the elastic net.
 */
Eigen::MatrixXd LARS(
    const Eigen::VectorXd& y,  // VOI
    const Eigen::MatrixXd& X, // Predictors
    const double& l2 = 10e-6, // l2 Penalty
    double l1 = NAN, // l1 penalty (used for stopping)
    int selected_in = INT_MAX, // Number of selected variables
    int steps = INT_MIN, // Number of steps until stopping
    const double& comp_null = 10e-15// Computational zero
)
{
  /* Dummies */
  
  // Integers
  const int N = static_cast<int>(X.cols()), T = static_cast<Eigen::Index>(X.rows());
  int selected = selected_in, just_left = -1, curr_var_index = -1, gamma_index = -1, size_A_C = N, size_A = 0, s = 0, drop_index = -1;
  
  // Bools
  bool drop = 0;
  
  // Reals
  double gamma = DBL_MAX, gamma_hat = DBL_MAX, A_A = DBL_MAX, gamma_tilde = DBL_MAX, C_hat = DBL_MAX, l2_sqrt = std::sqrt(l2), l2_sqrt_inv = 1 / std::sqrt(1 + l2);
  
  // Matrices
  Eigen::MatrixXd L = Eigen::MatrixXd::Zero(N, N), full_path_beta = Eigen::MatrixXd::Zero(N, 1);
  
  // Vectors
  Eigen::VectorXd w_A_vec = Eigen::VectorXd::Zero(N), L_T_G_inv = Eigen::VectorXd::Zero(N), G_A_inv_one = Eigen::VectorXd::Zero(N), g_tilde = Eigen::VectorXd::Zero(N),
    beta_curr = Eigen::VectorXd::Zero(N), u_A = Eigen::VectorXd::Zero(N + T), a(N), residuals = Eigen::VectorXd::Zero(T + N),
    c = l2_sqrt_inv * X.transpose() * y, beta_hat = Eigen::VectorXd::Zero(N), sign = Eigen::VectorXd::Zero(N);
  Eigen::VectorXi A_C_set = Eigen::VectorXi::LinSpaced(N, 0, N - 1), A_set = Eigen::VectorXi::Constant(N, -1);
  
  // Special cases and misshandling
  if (!(std::isnan(l1)) && (selected != INT_MAX))
  {
    std::cout << '\n' << "Error! Both penalty and number of variables is provided. Termination criterion is ambiguous. Only provide either of them." << '\n';
    return EXIT_FAILURE * Eigen::MatrixXd::Ones(N, steps);
  }
  else if (l1 < 0 || (selected < 0 && selected != INT_MAX) || (steps < 0 && steps != INT_MIN))
  {
    std::cout << "l1 = " << l1 << '\t' << "selected = " << selected << '\t' << "steps = " << steps << '\t';
    std::cout << '\n' << "Error! A termination criterion ('l1', 'selected', or 'steps') has negative value." << '\n';
    return EXIT_FAILURE * Eigen::MatrixXd::Ones(N, steps);
  }
  else if ((!(std::isnan(l1)) && ((2 * c.cwiseAbs().col(0).maxCoeff() / l2_sqrt_inv) <= l1)) || selected == 0)
  {
    return Eigen::MatrixXd::Zero(N, steps);
  }
  
  // Set the default stopping criterion with respect to number of variables selected
  if (l2 == 0.)
  {
    selected = (N <= (T - 1)) ? N : T - 1;
  }
  else if (N < selected)
  {
    selected = N;
  }
  
  // Redefinitions
  steps = ((steps == INT_MIN) ? 50 * (T <= N - 1 ? T : (N - 1)) : steps);
	full_path_beta.conservativeResize(N, steps + 1);
  full_path_beta.setZero();
  residuals.head(T) = y;
  residuals.tail(N).setZero();
  Eigen::VectorXd pen(steps + 1);
  pen(0) = c.cwiseAbs().col(0).maxCoeff();
  
  /* LARS-EN loop */
  while (s < steps && size_A < selected)
  {
    
    // Calculate current maximum correlation and retrieve the index of the corresponding variable evaluated at the current step
    C_hat = c(A_C_set.head(size_A_C)).cwiseAbs().maxCoeff(&just_left);
    
    if (drop == 0)
    {
      
      /* Case 1: Previously no variable has just been dropped */
      
      // Add the variable to the active set and rase the variable from the inactive set
      curr_var_index = A_C_set(just_left);
      --size_A_C;
      ++size_A;
      A_set(size_A - 1) = curr_var_index;
      sign(size_A - 1) = double(0 < c(curr_var_index)) - double(c(curr_var_index) < 0);
      A_C_set(Eigen::seq(just_left, N - 2)) = A_C_set(Eigen::seq(just_left + 1, N - 1)).eval();
      A_C_set(N - 1) = -1;
      
      if (s == 0)
      {
        
        // Create Gramm-Matrix
        L(0, 0) = std::sqrt(((X.col(curr_var_index).transpose() * X.col(curr_var_index))(0, 0) + l2) / (1 + l2));
        
      }
      else
      {
        
        // Update Cholesky
        cholUpdate(L, X(Eigen::all, curr_var_index), X(Eigen::all, A_set.head(size_A - 1)), -1, l2);
        
      }
    }
    else if (drop == 1 || size_A == N)
    {
      
      /* Case 1: Previously no variable has just been dropped */
      
      // No new variable will be added since the last step has led to taking an "incomplete" LARS step
      curr_var_index = -1;
      drop = 0;
      
    }
    
    // Calculate equiengular vector
    G_A_inv_one.head(size_A) = sign.head(size_A);
    L.topLeftCorner(size_A, size_A).triangularView<Eigen::Lower>().solveInPlace(G_A_inv_one.head(size_A));
    L.topLeftCorner(size_A, size_A).transpose().triangularView<Eigen::Upper>().solveInPlace(G_A_inv_one.head(size_A));
    A_A = 1.0 / (std::sqrt((G_A_inv_one.head(size_A).transpose() * sign.head(size_A))(0)));
    Eigen::VectorXd w_A = A_A * G_A_inv_one.head(size_A);
    w_A_vec(A_set.head(size_A)) = w_A;
    u_A.head(T) = l2_sqrt_inv * (X(Eigen::all, A_set.head(size_A)) * w_A);
    u_A.tail(N) = l2_sqrt * l2_sqrt_inv * w_A_vec;
    
    /* Computing the step-sizes */
    
    // Calculate the maximum feasible step size (LARS-LASSO-Modification)
    gamma_tilde = DBL_MAX;
    for (int nn : A_set.head(size_A))
    {
      
      double g_curr = (-1 * (beta_hat(nn) / w_A_vec(nn)));
      if (g_curr < gamma_tilde && comp_null < g_curr)
      {
        
        gamma_tilde = g_curr;
        gamma_index = nn;
        
      }
      
    }
    
    if (N == size_A)
    {
      // For the last step, just go all the way and set gamma_hat to the maximum correlation
      gamma_hat = C_hat / A_A;
      
    }
    else
    {
      
      // Compute step size of the current LARS step
      a.head(size_A_C) = (X(Eigen::all, A_C_set.head(size_A_C)).transpose() * u_A.head(T) + l2_sqrt * u_A.tail(N)(A_C_set.head(size_A_C))) * l2_sqrt_inv;
      gamma_hat = C_hat / A_A;
      
      for (int nn = 0; nn < size_A_C; ++nn)
      {
        
        double CAm = (C_hat - c(A_C_set(nn))) / (A_A - a(nn));
        double CAp = (C_hat + c(A_C_set(nn))) / (A_A + a(nn));
        
        if (CAm < gamma_hat && comp_null < CAm)
        {
          gamma_hat = CAm;
        }
        else if (CAp < gamma_hat && comp_null < CAp)
        {
          gamma_hat = CAp;
        }
      }
    }
    
    /* Updating beta_hat, the residuals, and the correlation vector */
    
    // If gamma_hat is bigger then gamma_tilde, it is not possible to do a complete step due to sign restrictions on the coefficients
    // In this case the variable that would switch signs is dropped and the step is only as large as necessary to make the coefficient
    // of the variable that is dropped go to zero.
    gamma = (gamma_tilde < gamma_hat) ? gamma_tilde : gamma_hat;
    beta_curr = beta_hat;
    beta_hat += (gamma * w_A_vec);
    full_path_beta.col(s) = beta_hat;
    residuals -= (gamma * u_A);
    c = (X.transpose() * residuals.head(T) + l2_sqrt * residuals.tail(N)) * l2_sqrt_inv;
    
    // Check whether the program should be stopped early due to the li penalty
    pen(s + 1) = pen(s) - std::abs(gamma * A_A);
    if (!(std::isnan(l1)) && (((pen(s + 1) * 2) / l2_sqrt_inv) <= l1)) {
      
      double ps1_l2 = pen(s + 1) * 2 / l2_sqrt_inv;
      double 	ps_l2 = pen(s) * 2 / l2_sqrt_inv;
      beta_hat = (((ps_l2 - l1) / (ps_l2 - ps1_l2)) * beta_hat + ((l1 - ps1_l2) / (ps_l2 - ps1_l2)) * beta_curr) * l2_sqrt_inv;

      full_path_beta.col(s) = beta_hat;
      full_path_beta.conservativeResize(N, s + 1);
      
      return full_path_beta;
      
    }
    
    /* Add or remove variacles */
    
    if (gamma_tilde < gamma_hat)
    {
      
      /* Drop situation (for computational reasons cast the coefficients as zeros explicitly) */
      
      drop = 1;
      beta_hat(gamma_index) = 0.;
      w_A_vec(gamma_index) = 0.;
      u_A.tail(N)(gamma_index) = 0.;
      ++size_A_C;
      A_C_set(size_A_C - 1) = gamma_index;
      (A_set.array() == gamma_index).maxCoeff(&drop_index);
      if (drop_index != N - 1)
      {
        
        A_set(Eigen::seq(drop_index, N - 2)) = A_set(Eigen::seq(drop_index + 1, N - 1));
        sign(Eigen::seq(drop_index, N - 2)) = sign(Eigen::seq(drop_index + 1, N - 1));
        
      }
      A_set(N - 1) = -1;
      sign(N - 1) = 0;
      --size_A;
      
      // Downdate the Gram matrix
      cholDowndate(L, Eigen::VectorXd::Zero(1), X(Eigen::all, A_set.head(size_A)), drop_index, l2);
      
    }
    else
    {
      
      // If all variables have non-zero coefficients -> return
      if (N == size_A)
      {
        // Return the penalties or the coefficient vector depending on the needs
        full_path_beta.col(s) = beta_hat;
        full_path_beta.conservativeResize(N, s + 1);

        return full_path_beta;
      }
    }
    ++s;
  }
  
  /* End LARS-EN loop */

  full_path_beta.col(s) = beta_hat;
  full_path_beta.conservativeResize(N, s + 1);
  return full_path_beta;
};

// -------- R-Wrapper (.Call via Rcpp) --------

// [[Rcpp::export]]
Rcpp::NumericMatrix lars(const Eigen::Map<Eigen::VectorXd>& y,
                                 const Eigen::Map<Eigen::MatrixXd>& X,
                                 double l2 = 1.0e-5,
                                 Rcpp::Nullable<double> l1 = R_NilValue,
                                 Rcpp::Nullable<int> selected_in = R_NilValue,
                                 Rcpp::Nullable<int> steps = R_NilValue,
                                 double comp_null = 1.0e-15)
{
  const double l1v = l1.isNull() ? NAN : Rcpp::as<double>(l1);
  const int sel   = selected_in.isNull() ? std::numeric_limits<int>::max() : Rcpp::as<int>(selected_in);
  const int stp   = steps.isNull() ? std::numeric_limits<int>::min() : Rcpp::as<int>(steps);
  
  Eigen::MatrixXd b = LARS(y, X, l2, l1v, sel, stp, comp_null);
  return Rcpp::wrap(b);
};


#include <Rcpp.h>
#ifdef RCPP_USE_GLOBAL_ROSTREAM
Rcpp::Rostream<true>&  Rcpp::Rcout = Rcpp::Rcpp_cout_get();
Rcpp::Rostream<false>& Rcpp::Rcerr = Rcpp::Rcpp_cerr_get();
#endif

// lars
Rcpp::NumericMatrix lars(const Eigen::Map<Eigen::VectorXd>& y, const Eigen::Map<Eigen::MatrixXd>& X, double l2, Rcpp::Nullable<double> l1, Rcpp::Nullable<int> selected_in, Rcpp::Nullable<int> steps, double comp_null);
RcppExport SEXP sourceCpp_8_lars(SEXP ySEXP, SEXP XSEXP, SEXP l2SEXP, SEXP l1SEXP, SEXP selected_inSEXP, SEXP stepsSEXP, SEXP comp_nullSEXP) {
BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const Eigen::Map<Eigen::VectorXd>& >::type y(ySEXP);
    Rcpp::traits::input_parameter< const Eigen::Map<Eigen::MatrixXd>& >::type X(XSEXP);
    Rcpp::traits::input_parameter< double >::type l2(l2SEXP);
    Rcpp::traits::input_parameter< Rcpp::Nullable<double> >::type l1(l1SEXP);
    Rcpp::traits::input_parameter< Rcpp::Nullable<int> >::type selected_in(selected_inSEXP);
    Rcpp::traits::input_parameter< Rcpp::Nullable<int> >::type steps(stepsSEXP);
    Rcpp::traits::input_parameter< double >::type comp_null(comp_nullSEXP);
    rcpp_result_gen = Rcpp::wrap(lars(y, X, l2, l1, selected_in, steps, comp_null));
    return rcpp_result_gen;
END_RCPP
}
