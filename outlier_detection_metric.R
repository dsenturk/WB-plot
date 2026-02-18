#####################################################################################
## Description: Functions for conducting a Monte Carlo simulation study to evaluate
##              and compare different density outlier detection methods. The simulation
##              framework applies the Wasserstein boxplot and skewness adjusted
##              Wasserstein boxplot, functional boxplot based on modified band
##              depth (MBD) and extremal depth (ED), the outliergram (OG),
##              total variation depth (TVD) combined with modified shape
##              similarity, and magnitude-shape plot based on directional
##              outlyingness (DO) to simulated data. It calculates performance
##              metrics such as True Positive Rate (TPR) and False Positive
##              Rate (FPR) for each method. The results are aggregated across
##              multiple iterations to provide a comprehensive comparison.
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
list.of.packages <- c("fda", "fdaoutlier", "roahd")
new.packages <- list.of.packages[!(list.of.packages %in% installed.packages()[,"Package"])]
if (length(new.packages)) install.packages(new.packages)
library(fda)


# A function to run the full Monte Carlo simulation for a given scenario
run_monte_carlo <- function(iterations,
                            n_samples,
                            sim_function,
                            sim_params,
                            plot_boxplots,
                            grid = seq(from = -10, to = 10, length.out = 100),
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
  ##   grid:            A numeric vector specifying the grid points at which the
  ##                    densities are evaluated.
  ##   xlims, ylims:    Numeric vectors of length 2 specifying the x and y axis
  ##                    limits for the plots.
  ## Returns:
  ##   A data frame summarizing outlier detection performance across all
  ##   Monte Carlo iterations. Each row corresponds to one iteration and
  ##   includes:
  ##     - iteration: iteration number
  ##
  ##     - wb_TPR, wb_skew_TPR, bd_TPR, ed_TPR, outliergram_TPR, tvd_TPR,
  ##       dir_out_TPR: True Positive Rates (TPR) for Wasserstein boxplot,
  ##       skewness-adjusted Wasserstein boxplot, functional boxplot based on
  ##       modified band depth (bd) and extremal depth (ed), outliergram,
  ##       total variation depth (tvd), and directional outlyingness (dir_out)
  ##
  ##     - wb_FPR, wb_skew_FPR, bd_FPR, ed_FPR, outliergram_FPR, tvd_FPR,
  ##       dir_out_FPR: False Positive Rates (FPR) for the same seven methods
  ##
  ##     - wb_out, wb_skew_out, bd_out, ed_out, outliergram_out, tvd_out,
  ##       dir_out_out: Number of outliers flagged by each method
  #############################################################################
  
  # Initialize an empty data frame to store results
  results_df <- data.frame(
    iteration = integer(),
    
    # --- TPR ---
    wb_TPR = numeric(),
    wb_skew_TPR = numeric(),
    bd_TPR = numeric(),
    ed_TPR = numeric(),
    outliergram_TPR = numeric(),
    tvd_TPR = numeric(),
    dir_out_TPR = numeric(),
    
    # --- FPR ---
    wb_FPR = numeric(),
    wb_skew_FPR = numeric(),
    bd_FPR = numeric(),
    ed_FPR = numeric(),
    outliergram_FPR = numeric(),
    tvd_FPR = numeric(),
    dir_out_FPR = numeric(),
    
    # --- Number flagged ---
    wb_out = integer(),
    wb_skew_out = integer(),
    bd_out = integer(),
    ed_out = integer(),
    outliergram_out = integer(),
    tvd_out = integer(),
    dir_out_out = integer()
  )
  
  
  for (i in 1:iterations) {
    cat("Iteration:", i, "\n")
    
    # Simulate data using the provided function and parameters
    sim_data <- do.call(sim_function, c(n = n_samples, sim_params))
    
    # Extract the data matrix and outlier indices
    data_matrix <- as.matrix(sim_data[[1]]) 
    outlier_indices <- sim_data$outlier_indices
    
    # Run the outlier detection and get metrics
    metrics <- run_simulation_iteration(
      data_matrix,
      outlier_indices,
      plot_boxplots,
      grid = grid,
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
                                     grid = seq(from = -10, to = 10, length.out = 100),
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
  ##   grid:              A numeric vector specifying the grid points at which the 
  ##                      densities are evaluated.
  ##   xlims, ylims:      Numeric vectors of length 2 specifying the x and y axis
  ##                      limits for the plots.
  ## Returns:
  ##   A single-row data frame summarizing the performance of the seven
  ##   outlier detection methods applied to this dataset. The columns include:
  ##
  ##     - wb_TPR:           True Positive Rate (TPR) for Wasserstein Boxplot
  ##     - wb_skew_TPR:      TPR for Skewness-adjusted Wasserstein Boxplot
  ##     - bd_TPR:           TPR for Functional Boxplot (Modified Band Depth)
  ##     - ed_TPR:           TPR for Functional Boxplot (Extremal Depth)
  ##     - outliergram_TPR:  TPR for Outliergram
  ##     - tvd_TPR:          TPR for Total Variation Depth
  ##     - dir_out_TPR:      TPR for Directional Outlyingness
  ##
  ##     - wb_FPR:           False Positive Rate (FPR) for Wasserstein Boxplot
  ##     - wb_skew_FPR:      FPR for Skewness-adjusted Wasserstein Boxplot
  ##     - bd_FPR:           FPR for Functional Boxplot (Modified Band Depth)
  ##     - ed_FPR:           FPR for Functional Boxplot (Extremal Depth)
  ##     - outliergram_FPR:  FPR for Outliergram
  ##     - tvd_FPR:          FPR for Total Variation Depth
  ##     - dir_out_FPR:      FPR for Directional Outlyingness
  ##
  ##     - wb_out:           Number of outliers flagged by Wasserstein Boxplot
  ##     - wb_skew_out:      Number flagged by Skewness-adjusted WB
  ##     - bd_out:           Number flagged by Functional Boxplot (MBD)
  ##     - ed_out:           Number flagged by Functional Boxplot (ED)
  ##     - outliergram_out:  Number flagged by Outliergram
  ##     - tvd_out:          Number flagged by Total Variation Depth
  ##     - dir_out_out:      Number flagged by Directional Outlyingness
  #############################################################################
  
  # Determine normal and outlier counts
  data_matrix <- as.matrix(data_matrix)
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
  
  
  # Wasserstein Boxplot
  wb_out <- wbplot(
    target = t(data_matrix),
    type = "within",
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
    target = t(data_matrix),
    type = "within",
    x_coord = as.numeric(colnames(data_matrix)),
    considerskewness = TRUE,
    plot = plot_boxplots,
    xlim = xlims,
    ylim = ylims,
    xlab = "x",
    ylab = "Density",
    main = "Skewness-adjusted Wasserstein Boxplot"
  )$outpoint
  
  # Functional Boxplot using Modified Band Depth (MBD)
  bd_out <- fda::fbplot(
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
  
  # Extremal Depth
  ed_out <- functional_boxplot(
    dts = data_matrix,
    depth_method = "extremal")$outliers
  
  # Outliergram
  fdata <- fData(grid, data_matrix)
  outliergram_out <- outliergram(fdata)$ID_outliers
  
  # Total Variation Depth
  tvd_out <- tvdmss(dts=data_matrix)$outliers
  
  # Directional Outlyingness
  dir_out_out <- msplot(data_matrix)$outliers
  
  # Calculate and return metrics
  metrics <- data.frame(
    # --- TPR ---
    wb_TPR        = sum(wb_out %in% outlier_indices) / n_outliers,
    wb_skew_TPR   = sum(wb_skew_out %in% outlier_indices) / n_outliers,
    bd_TPR        = sum(bd_out %in% outlier_indices) / n_outliers,
    ed_TPR        = sum(ed_out %in% outlier_indices) / n_outliers,
    outliergram_TPR = sum(outliergram_out %in% outlier_indices) / n_outliers,
    tvd_TPR       = sum(tvd_out %in% outlier_indices) / n_outliers,
    dir_out_TPR   = sum(dir_out_out %in% outlier_indices) / n_outliers,
    
    # --- FPR ---
    wb_FPR        = sum(wb_out %in% setdiff(1:n_samples, outlier_indices)) / n_normal,
    wb_skew_FPR   = sum(wb_skew_out %in% setdiff(1:n_samples, outlier_indices)) / n_normal,
    bd_FPR        = sum(bd_out %in% setdiff(1:n_samples, outlier_indices)) / n_normal,
    ed_FPR        = sum(ed_out %in% setdiff(1:n_samples, outlier_indices)) / n_normal,
    outliergram_FPR = sum(outliergram_out %in% setdiff(1:n_samples, outlier_indices)) / n_normal,
    tvd_FPR       = sum(tvd_out %in% setdiff(1:n_samples, outlier_indices)) / n_normal,
    dir_out_FPR   = sum(dir_out_out %in% setdiff(1:n_samples, outlier_indices)) / n_normal,
    
    # --- Number of outliers flagged ---
    wb_out        = length(wb_out),
    wb_skew_out   = length(wb_skew_out),
    bd_out        = length(bd_out),
    ed_out        = length(ed_out),
    outliergram_out = length(outliergram_out),
    tvd_out       = length(tvd_out),
    dir_out_out   = length(dir_out_out)
  )
  
  return(metrics)
}
