# imputation-free-missing-data-methods-ISTAT
Master's thesis of the double degree programme in Statistical Methods and Applications, Sapienza University of Rome (Italy), and Data Science for Public Decision Making, ENSAI of Rennes (France), written after completing an internship 
with the Italian National Statistical Institute (ISTAT). The code is in R.

## Where to start
The full text is in [`MASCI_thesis.pdf`](MASCI_thesis.pdf), which explains the modelling choices, the
assumptions and the results. This repository holds the supporting code.

## Question
One consequence of the COVID-19 pandemic was a growing non-response in Official surveys. The standard procedures adopted by National Statistical Instutes to deal with missing data usually revolve around imputation, which add additional uncertainty, which grows the more data are missing. Is there a way to avoid this problem and bypass the imputation step entirely? The answer is affirmative and the thesis work focused on methods that estimate the model directly
from incomplete data and how they compare with imputation.

## Design
- **Data**: the Italian Labour Force Survey, with a specific focus on seven 0-10 job satisfaction scales used as
  indicators of a single latent factor, with four auxiliary variables.
- **Main methods**: Full Information Maximum Likelihood (FIML) and Two-Stage Robust
  Estimation (TSRE) as the imputation-free methods.
- **Benchmarks**: complete-case analysis (CCA), hot deck (HD), stochastic regression imputation (SRI) and
  multiple imputation (MICE) as the benchamrk imputation based methods.
- **Checks**: Mahalanobis distances to investigate the observations downweighted by TSRE
  (they turned out to be genuine outliers rather than a specific group of workers) and
  sensitivity analyses with monotone and non-monotone missing-at-random patterns.

## Files
- `MASCI_thesis.pdf`: the thesis
- `RCFL 2025 Q3.R`: the full analysis pipeline as a single, self-contained R script

## Requirements
R with `lavaan`, `mice`, `dplyr` and `ggplot2`.

## Data
The microdata come from the ISTAT Labour Force Survey and are not included. 
