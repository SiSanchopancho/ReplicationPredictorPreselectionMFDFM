# ReplicationPredictorPreselectionMFDFM
A revised version of the code used in "Predictor Preselection for Mixed-Frequency Dynamic Factor Models: A Simulation Study With an Empirical Application to GDP Nowcasting" (DOI: https://doi.org/10.1002/for.3193) by Dr. Karsten Schweikert and I.

## Introduction

This repository contains the bulk of the code used in the following paper:

Franjic, D., & Schweikert, K. (2025). Predictor Preselection for Mixed‐Frequency Dynamic Factor Models: A Simulation Study With an Empirical Application to GDP Nowcasting. Journal of Forecasting, 44(2), 255-269.

It simulates data from a dynamic factor model (DFM) and evaluates the performance of several targeted predictor (TP) model specifications against several benchmarks using the root squared nowcasting error (RMSNE). For detailed methodology and results, please refer to the [paper]([https://ssrn.com/abstract=4733872](https://onlinelibrary.wiley.com/doi/full/10.1002/for.3193)).

Note that I did not upload every single parametrisation here, since running all of them takes quite a long time. You can still replicate the full set from the paper 1:1 by adding the specifications to Forecasting.R/Forecasting_SNR_H.R. If needed, I can also provide the complete parametrisation files on request. Also, I did not upload the setup for the empirical study, as the data sets contain proprietary material. However, the results reported in the paper were obtained using the same routines that are provided in ./Helper and ./Forecaster. The only parts missing are the data preparation and cleaning scripts. Upon request, I can share these files as well, though without the underlying data for the reasons mentioned above.

## Features

- **Flexible Simulation Parameters**: Allows a high degree of customisation of the model parameterisation.  
- **Core Routines Included**: Estimation and forecasting functions are fully implemented in `./Helper` and `./Forecaster`.  
- **Minimal Working Example**: Ready-to-run setup with one DGP specification as demonstration.  
- **Easily Extensible**: Additional DGPs and empirical setups can be added by editing `Forecasting.R` / `Forecasting_SNR_h.R`.  
- **Parallelisation Support**: Compatible with R’s `parallel` / `doSNOW` packages to speed up large simulations.  
- **Reproducible Outputs**: Produces forecast error metrics (e.g. RMSNE) and benchmark comparisons in a structured format.  
- **Open-Source**: Distributed under the GNU General Public License v3.0.  

## Prerequisites

- **R (≥ 4.0)** with the following packages:
  - `bigstatsr`
  - `doSNOW`
  - `foreach`
  - `parallel`
  - `Rcpp`
  - `glmnet`
  - `snow`
  - `tidyverse`
  - `data.table`
  - `lubridate`
  - `xts`
  - `zoo`
  - `Rcpp`
  - `RcppEigen`
- **Archived package**: [`nowcasting`](https://journal.r-project.org/archive/2019/RJ-2019-020/RJ-2019-020.pdf) by Serge de Valk, Daiane de Mattos and Pedro Ferreira (must be installed from source, as it is no longer on CRAN).
- - **System requirements**: A working C++14 toolchain (e.g. `g++`, `clang`, or Rtools on Windows) is required for compiling Rcpp code.  

## Usage

All estimation and forecasting routines are built in a modular way and can be easily plugged into other projects. The specification of the forecasting and targeting procedures is largely outsourced into separate helper functions, so the core routines stay clean and flexible. Users can either run the provided simulation setups as they are, or swap in their own data and specifications with minimal changes.  

## License

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

© 2025 Domenic Franjic

This project is licensed under the **GNU General Public License v3.0**. See the [LICENSE](LICENSE) file for details.

## Acknowledgements

This work is partially based on the LARS-EN algorithms found in:

- Zou H, Hastie T (2020). elasticnet: Elastic-Net for Sparse Estimation and Sparse PCA. R package version 1.3, <https://CRAN.R-project.org/package=elasticnet>.

I also utilise the following libraries:

- **Eigen 3**: Guennebaud, G., Jacob, B., & Others (2010). *Eigen v3*. [http://eigen.tuxfamily.org](http://eigen.tuxfamily.org)

## Contributing

Contributions are welcome! Please open an issue or submit a pull request for any improvements or bug fixes.

**To Contribute:**

1. Fork the repository.
2. Create a new branch for your feature or bug fix.
3. Commit your changes with descriptive messages.
4. Push to your fork and submit a pull request.

## Support

If you have any questions or need assistance, please open an issue on the GitHub repository or contact us via email.

## Contact

- **Name**: Domenic Franjic
- **Institution**: University of Hohenheim
- **Department**: Econometrics and Statistics, Core Facility Hohenheim
- **E-Mail**: franjic@uni-hohenheim.de
