`.sourceCpp_2_DLLInfo` <- dyn.load('C:/Users/Domen/Dropbox/GitHub/TP_Eval/Code Version Public/Simulations/Forecaster/.rcppcache/sourceCpp-x86_64-w64-mingw32-1.0.13/sourcecpp_1d347e4f24ed/sourceCpp_3.dll')

lars <- Rcpp:::sourceCppFunction(function(y, X, l2 = 1.0e-5, l1 = NULL, selected_in = NULL, steps = NULL, comp_null = 1.0e-15) {}, FALSE, `.sourceCpp_2_DLLInfo`, 'sourceCpp_2_lars')

rm(`.sourceCpp_2_DLLInfo`)
