# WB-plot

## Contents of this folder

-   WBplot_tutorial.Rmd: A step-by-step implementation of the proposed Wasserstein boxplots and the associated simulation procedures described in Section 5 of 'Wasserstein Boxplots for Analysis of EEG Power Spectral Densities with Applications to Autism'.

-   WBplot_function.R: Function for the proposed within-sample and/or cross-sample Wasserstein boxplots described in Section 3.1 and 3.2 of 'Wasserstein Boxplots for Analysis of EEG Power Spectral Densities with Applications to Autism'.

-   cov_adj_bplot.R: Function for the proposed covariate-adjusted boxplot described in Section 3.3 of 'Wasserstein Boxplots for Analysis of EEG Power Spectral Densities with Applications to Autism'.

-   simulate_data.R: Function for simulating one data set for each scenario under the simulation design described in Section 5 of 'Wasserstein Boxplots for Analysis of EEG Power Spectral Densities with Applications to Autism'.

-   outlier_detection_metric.R: Functions for Monte Carlo simulations to assess outlier detection performance (TPR, FPR) of functional boxplots, Wasserstein boxplots, and skewness-adjusted Wasserstein boxplots, as described in Section 5.1 of 'Wasserstein Boxplots for Analysis of EEG Power Spectral Densities with Applications to Autism'.

## Introduction

The contents of this folder allow for the implementation of the Wasserstein boxplots proposed in "Wasserstein Boxplots for Analysis of EEG Power Spectral Densities with Applications to Autism". Users can simulate a data set for various scenarios and apply the proposed Wasserstein boxplots, as described in Section 5 of the paper. Detailed instructions on how to perform the aforementioned procedures are included in `WBplot_tutorial.Rmd`.

## Requirements

-   The included R programs require R 4.4.3 and the packages and files listed in `WBplot_tutorial.Rmd`.

## Installation

Load the R program files into the global environment and install the required packages using commands in `WBplot_tutorial.Rmd`.
