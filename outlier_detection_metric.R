#####################################################################################
## Description: Functions for conducting a Monte Carlo simulation study to evaluate
##              and compare different density outlier detection methods. The simulation
##              framework applies Functional Boxplot, Wasserstein Boxplot, and
##              Skewness-adjusted Wasserstein Boxplot to simulated data and calculates
##              performance metrics such as True Positive Rate (TPR) and False Positive
##              Rate (FPR) for each method. The results are aggregated across multiple
##              iterations to provide a comprehensive comparison.
#####################################################################################

## Main Functions Included:
##   1. run_monte_carlo: A function to run the full Monte Carlo simulation for a given
##                       data generation scenario and a specified number of iterations.
##
##   2. run_simulation_iteration: A function that performs a single iteration of
##                                the simulation, applying the outlier detection
##                                methods and calculating performance metrics.

#####################################################################################


# --- Package Management ---
list.of.packages <- "fda"
new.packages <- list.of.packages[!(list.of.packages %in% installed.packages()[,"Package"])]
if (length(new.packages)) install.packages(new.packages)
library(fda)


# A function to run the full Monte Carlo simulation for a given scenario
run_monte_carlo <- function(iterations,
                            n_samples,
                            sim_function,
                            sim_params,
                            plot_boxplots,
                            xlims = NULL,   
                            ylims = NULL) {
  
  #############################################################################
  ## Description: Executes a full Monte Carlo simulation to compare the
  ##              performance of different outlier detection methods.
  ##              It iterates a specified number of times, generating new data
  ##              in each iteration, and aggregates the performance metrics.
  ## Args:
  ##   iterations:      The number of Monte Carlo iterations to run.
  ##   n_samples:       The number of observations to simulate in each iteration.
  ##   sim_function:    Function that generates one simulated dataset. 
  ##                    Options include:
  ##                      * simulate_contaminated_gaussian
  ##                      * simulate_transport_family_densities
  ##                      * simulate_transport_scaling_densities
  ##   sim_params: Extra arguments passed to the simulation function. 
  ##             Required fields depend on the chosen scenario:
  ##     1. simulate_contaminated_gaussian:
  ##        - contamination_type: "mean", "variance", or "both"
  ##        - contamination_scale: magnitude of shift/scale
  ##        - contamination_prop: proportion of outliers
  ##
  ##     2. simulate_transport_family_densities:
  ##        - contamination_prop: proportion of outliers
  ##        - k_val_typical: transport map parameter for typical observations
  ##        - k_val_outlier: transport map parameter for outliers
  ##
  ##     3. simulate_transport_scaling_densities:
  ##        - contamination_prop: proportion of outliers
  ##        - scheme: "symmetric" or "asymmetric" 
  ##        - alpha_range_typical: scaling range for typical observations
  ##
  ##   plot_boxplots:   A logical value indicating whether to plot the boxplots
  ##                    for each iteration (should be FALSE for a large number
  ##                    of iterations).
  ##   xlims, ylims:    Numeric vectors of length 2 specifying the x and y axis
  ##                    limits for the plots.
  ## Returns:
  ##   A data frame summarizing outlier detection performance across all 
  ##   Monte Carlo iterations. Each row corresponds to one iteration and 
  ##   includes:
  ##     - iteration: iteration number
  ##     - bd_TPR, wb_TPR, wb_skew_TPR: true positive rates (TPR) for 
  ##           functional boxplot (bd), Wasserstein boxplot (wb), and 
  ##           skewness-adjusted Wasserstein boxplot (wb_skew)
  ##     - bd_FPR, wb_FPR, wb_skew_FPR: false positive rates (FPR) for 
  ##           the same three methods
  ##     - bd_out, wb_out, wb_skew_out: number of outliers flagged by 
  ##           each method
  #############################################################################
  
  # Initialize an empty data frame to store results
  results_df <- data.frame(
    iteration = integer(),
    bd_TPR = numeric(), wb_TPR = numeric(), wb_skew_TPR = numeric(),
    bd_FPR = numeric(), wb_FPR = numeric(), wb_skew_FPR = numeric(),
    bd_out = integer(), wb_out = integer(), wb_skew_out = integer()
  )
  
  for (i in 1:iterations) {
    cat("Iteration:", i, "\n")
    
    # Simulate data using the provided function and parameters
    sim_data <- do.call(sim_function, c(n = n_samples, sim_params))
    
    # Extract the data matrix and outlier indices
    data_matrix <- sim_data[[1]] # Assuming the first element is the data matrix
    outlier_indices <- sim_data$outlier_indices
    
    # Run the outlier detection and get metrics
    metrics <- run_simulation_iteration(
      data_matrix,
      outlier_indices,
      plot_boxplots,
      xlims = xlims,
      ylims = ylims
    )
    
    
    # Add iteration number to the metrics and append to the results
    metrics$iteration <- i
    results_df <- rbind(results_df, metrics)
  }
  
  return(results_df)
}


# A helper function to run a single Monte Carlo simulation iteration
run_simulation_iteration <- function(data_matrix,
                                     outlier_indices,
                                     plot_boxplots,
                                     xlims = NULL,  
                                     ylims = NULL
) {
  
  #############################################################################
  ## Description: Performs a single iteration of a Monte Carlo simulation.
  ##              It applies three different  outlier detection methods
  ##              (Functional Boxplot, Wasserstein Boxplot, and Skewness-adjusted
  ##              Wasserstein Boxplot) to a simulated dataset and calculates
  ##              key performance metrics (True Positive Rate and False Positive Rate)
  ##              for each method.
  ## Args:
  ##   data_matrix:       A d x n data matrix where d is the number of points at
  ##                      which the functions are evaluated and n is the number of
  ##                      density observations.
  ##   outlier_indices:   A vector of indices indicating the true outliers in the data_matrix.
  ##   plot_boxplots:     A logical value indicating whether to plot the boxplots
  ##                      for this iteration.
  ##   xlims, ylims:      Numeric vectors of length 2 specifying the x and y axis
  ##                      limits for the plots.
  ## Returns:
  ##   A single-row data frame summarizing the performance of the three 
  ##   outlier detection methods applied to this dataset. The columns include:
  ##
  ##     - bd_TPR:       True Positive Rate (TPR) for Functional Boxplot
  ##     - wb_TPR:       TPR for Wasserstein Boxplot
  ##     - wb_skew_TPR:  TPR for Skewness-adjusted Wasserstein Boxplot
  ##
  ##     - bd_FPR:       False Positive Rate (FPR) for Functional Boxplot
  ##     - wb_FPR:       FPR for Wasserstein Boxplot
  ##     - wb_skew_FPR:  FPR for Skewness-adjusted Wasserstein Boxplot
  ##
  ##     - bd_out:       Number of outliers flagged by Functional Boxplot
  ##     - wb_out:       Number of outliers flagged by Wasserstein Boxplot
  ##     - wb_skew_out:  Number of outliers flagged by Skewness-adjusted 
  ##                     Wasserstein Boxplot
  #############################################################################
  
  # Determine normal and outlier counts
  n_samples <- nrow(data_matrix)
  n_outliers <- length(outlier_indices)
  n_normal <- n_samples - n_outliers
  
  # If xlims not provided, use the column names of data_matrix
  if (is.null(xlims)) {
    xlims <- range(as.numeric(colnames(data_matrix)))
  }
  
  # Set y-axis limits if not provided
  if (is.null(ylims)) {
    ylims <- range(data_matrix, na.rm = TRUE)       # range of data
    ylims <- ylims + c(-0.05, 0.05)                 # small margin
    ylims[1] <- max(0, ylims[1])                    # ensure lower limit >= 0
  }
  
  # Functional Boxplot
  bd_out <- fbplot(
    fit = t(data_matrix),
    x = as.numeric(colnames(data_matrix)),
    plot = plot_boxplots,
    xlim = xlims,
    ylim = ylims,
    xlab = "x",
    ylab = "Density",
    prob = c(0.75, 0.5, 0.25),
    color = c("#D1F0A0", "#20BFD0", "#007799"),
    main = "Functional Boxplot"
  )$outpoint
  
  # Wasserstein Boxplot
  wb_out <- wbplot(
    type = "within",
    target = t(data_matrix),
    x_coord = as.numeric(colnames(data_matrix)),
    plot = plot_boxplots,
    xlim = xlims,
    ylim = ylims,
    xlab = "x",
    ylab = "Density",
    main = "Wasserstein Boxplot"
  )$outpoint
  
  # Skewness-adjusted Wasserstein Boxplot
  wb_skew_out <- wbplot(
    type = "within",
    target = t(data_matrix),
    x_coord = as.numeric(colnames(data_matrix)),
    considerskewness = TRUE,
    plot = plot_boxplots,
    xlim = xlims,
    ylim = ylims,
    xlab = "x",
    ylab = "Density",
    main = "Skewness-adjusted Wasserstein Boxplot"
  )$outpoint
  
  # Calculate and return metrics
  metrics <- data.frame(
    bd_TPR = sum(bd_out %in% outlier_indices) / n_outliers,
    wb_TPR = sum(wb_out %in% outlier_indices) / n_outliers,
    wb_skew_TPR = sum(wb_skew_out %in% outlier_indices) / n_outliers,
    bd_FPR = sum(bd_out %in% setdiff(1:n_samples, outlier_indices)) / n_normal,
    wb_FPR = sum(wb_out %in% setdiff(1:n_samples, outlier_indices)) / n_normal,
    wb_skew_FPR = sum(wb_skew_out %in% setdiff(1:n_samples, outlier_indices)) / n_normal,
    bd_out = length(bd_out), wb_out = length(wb_out), wb_skew_out = length(wb_skew_out)
  )
  
  return(metrics)
}
