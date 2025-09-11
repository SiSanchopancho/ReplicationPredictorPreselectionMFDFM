###################################################################################
############## Create loading matrices ############################################
############## This script should only be executed to retrieve different loading ##
############## matrices for the simulation DGPs. For replication purposes, it #####
############## should not be executed. Also, generating the random correlation ####
############## matrix of the error term is rather time consuming. Therefore, this #
############## script should really only be used when necessary. ##################
###################################################################################
#
# setwd(dirname(getActiveDocumentContext()$path))
# 
# # set.seed(27112021) Error?
# set.seed(20122021)
# 
# # Here the factor loading matrices forthe different DGP simulations are created.
# # For reproduceability of the results please do not re execute the file
# 
# # creating the factor loadings matrix for DGP1 and DGP 2
# Lambda1 = matrix(rbind(rnorm(4 * 2 * 1000, 0, 1)), 4, 2000)
# Lambda1_ir = matrix(rbind(rnorm(4 * 2 * 1000, 0, 1)), 4, 2000)
# save.image('Lambda1.RData')
# save.image('Lambda1_ir.RData')
# rm(list = ls())
# 
# # creating the factor loadings matrix for DGP3
# Lambda3 = matrix(rbind(rnorm(5 * 2000, 0, 1)), 5, 2000)
# Lambda3_ir = matrix(rbind(rnorm(5 * 2000, 0, 1)), 5, 2000)
# save.image('Lambda3.RData')
# save.image('Lambda3_ir.RData')
# rm(list = ls())
#
# # Creating the correlation matrix
# R <- rcorrmatrix(600)
# save.image('R.RData')
# rm(list = ls())
