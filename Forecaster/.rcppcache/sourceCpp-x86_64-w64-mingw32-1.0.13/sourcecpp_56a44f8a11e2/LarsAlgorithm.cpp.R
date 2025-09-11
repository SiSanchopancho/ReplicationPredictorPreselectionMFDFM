`.sourceCpp_1_DLLInfo` <- dyn.load('C:/Users/Domen/Dropbox/GitHub/TP_Eval/Code Version Public/Simulations/Forecaster/.rcppcache/sourceCpp-x86_64-w64-mingw32-1.0.13/sourcecpp_56a44f8a11e2/sourceCpp_2.dll')

lars <- Rcpp:::sourceCppFunction(function(y, X, l2 = 1.0e-5, l1 = NULL, selected_in = NULL, steps = NULL, comp_null = 1.0e-15) {}, FALSE, `.sourceCpp_1_DLLInfo`, 'sourceCpp_1_lars')

rm(`.sourceCpp_1_DLLInfo`)
