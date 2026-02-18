cov_adj_bplot <- function(target,                                     # A d-by-nx data matrix where nx is the number of target densities,
                                                                      # and d is the number of grid points at which the densities are evaluated.
                          ref,                                        # A d-by-ny data matrix where ny is the number of reference densities.
                          cov_target,                                 # An nx × p matrix (or a length-nx vector if p = 1) of covariates for the target densities.
                          cov_ref,                                    # An ny × p matrix (or a length-ny vector if p = 1) of covariates for the reference densities.     
                          x_coord = 1:nrow(target),                   # Coordinates of the x-axis for the densities. Defaults to 1:d.
                          plot = TRUE,                                # A logical value indicating whether to plot the covariate-adjusted boxplot. Defaults to TRUE.
                          prob = c(0.75, 0.5, 0.25),                  # A vector providing probabilities for defining central envelopes in decreasing order. 
                          color = c("#D1F0A0", "#20BFD0", "#007799"), # A vector giving the colors of central regions from light to dark.
                          outliercol = 2,                             # Color for the outlier curves. Defaults to be red.
                          barcol = 4,                                 # Color of bars in a functional boxplot. Defaults to be blue.
                          xlim = NULL,                                # X-axis limits for the plot. 
                          ylim = NULL,                                # Y-axis limits for the plot. 
                          xlab = "v",                                 # X-axis label for the plot. Defaults to "v".
                          ylab = expression(H(v)),                    # Y-axis label for the plot. Defaults to H(v).
                          ...) {
  
  #############################################################################
  ## Description: Function for producing the covariate-adjusted boxplots of the target densities
  ##              with respect to the reference densities conditioned on the given covariates. 
  ##              The function also allows users to obtain the Frechet regression residual plot
  ##              colored by the covariates.
  ## Args:        (see above)
  ## Returns:     A plot of covariate-adjusted boxplot for the given target densities 
  ##              with respect to the reference densities adjusted by the covariates,
  ##              and a list containing the following elements:
  ##              - H_plot: A plot of the Frechet regression residuals colored by the covariates.
  ##              - H_matrix： A nx × p matrix of the Frechet regression residuals 
  ##                           (transport maps H(v)) for each target density.
  ##              - covbplot_result: A list of results from the covariate-adjusted boxplot, containing: 
  ##                                 - depth: A vector of band depth for the Frechet regression residuals.
  ##                                 - outpoint: A vector of indices of the outlying residuals.
  ##                                 - medcurve: Index of the median curve in the covariate-adjusted boxplot.
  #############################################################################
  
  # --- Package Management ---
  packages <- c("dplyr", "tidyr", "ggplot2", "frechet", "fda", "fdadensity")
  new_packages <- packages[!(packages %in% installed.packages()[, "Package"])]
  if (length(new_packages)) {
    install.packages(new_packages)
  }
  lapply(packages, library, character.only = TRUE)
  
  # --- Input Validation ---
  stopifnot(is.matrix(target), is.matrix(ref))
  d <- nrow(target)
  nx <- ncol(target)
  ny <- ncol(ref)
  
  if (!is.numeric(x_coord) || length(x_coord) != d) {
    stop("x_coord must be a numeric vector of length nrow(target).")
  }
  
  cov_target <- as.matrix(cov_target)
  cov_ref    <- as.matrix(cov_ref)
  
  if (nrow(cov_target) != nx) {
    stop("Length of cov_target must equal ncol(target).")
  }
  if (nrow(cov_ref) != ny) {
    stop("Length of cov_ref must equal ncol(ref).")
  }
  if (is.null(colnames(cov_target))) colnames(cov_target) <- paste0("cov", seq_len(ncol(cov_target)))
  if (is.null(colnames(cov_ref)))    colnames(cov_ref)    <- colnames(cov_target)
  
  # --- Fréchet Regression ---
  ref_quantile <- apply(t(ref), 1, function(row) {
    fdadensity::dens2quantile(dens = row, dSup = x_coord)
  })
  
  frechet_cross <- GloDenReg(
    xin = cov_ref,
    qin = t(ref_quantile),
    xout = cov_target,
    optns = list(
      dSup = x_coord,
      qSup = seq(0, 1, length.out = length(x_coord))
    )
  )
  
  den_out <- frechet_cross$dout
  v <- x_coord
  delta_v <- v[2] - v[1]
  
  # --- Compute Transport Maps H(v) ---
  plot_data_list <- list()
  for (i in 1:nx) {
    Z <- as.numeric(target[, i])
    m <- as.numeric(den_out[i, ])
    
    # Normalize densities
    Z <- Z / sum(Z * delta_v)
    m <- m / sum(m * delta_v)
    
    # Compute CDFs with robust spline interpolation
    F_Z_vals <- cumsum(Z) * delta_v
    F_m_vals <- cumsum(m) * delta_v
    cdf_Z <- splinefun(v, F_Z_vals, method = "hyman") 
    
    # Compute inverse CDF (quantile function) of m (robust to ties + extrapolation)
    quantile_m <- approxfun(
      x     = F_m_vals,
      y     = v,
      method= "linear",
      ties  = "ordered",  
      rule  = 2           
    )
    quantile_m_safe <- function(p) {
      lo <- min(F_m_vals, na.rm = TRUE)
      hi <- max(F_m_vals, na.rm = TRUE)
      quantile_m(pmax(pmin(p, hi), lo))
    }
    
    # Compute H(v) = Q_m(F_Z(v)) - v
    H_values <- sapply(v, function(vv) {
      Fzv <- cdf_Z(vv)
      quantile_m_safe(Fzv) - vv
    })
    
    cov_row <- as.data.frame(matrix(cov_target[i, ], nrow = length(v),
                                    ncol = ncol(cov_target), byrow = TRUE))
    colnames(cov_row) <- colnames(cov_target)
    
    plot_data_list[[i]] <- cbind(
      data.frame(
        v = v,
        H = H_values,
        ID = factor(i)
      ),
      cov_row
    )
  }
  
  plot_df <- bind_rows(plot_data_list)
  
  # --- Generate Plot of H(v) ---
  cov_names <- colnames(cov_target)
  H_plots <- setNames(vector("list", length(cov_names)), cov_names)
  
  for (cn in cov_names) {
    tmp <- plot_df
    cov_vec <- tmp[[cn]]
    is_discrete <- is.factor(cov_vec) || is.character(cov_vec) || length(unique(na.omit(cov_vec))) <= 5
    tmp$covmap <- if (is_discrete) factor(cov_vec) else as.numeric(cov_vec)
    
    p <- ggplot(tmp, aes(x = v, y = H, group = ID, color = covmap)) +
      geom_line(linewidth = 0.6, alpha = 0.8) +
      labs(
        title = paste0("Transport Maps H(v)"),
        x = "v",
        y = expression(H(v)),
        color = cn
      ) +
      theme_minimal() +
      theme(
        plot.title = element_text(hjust = 0.5, size = 16),
        axis.title = element_text(size = 14),
        axis.text = element_text(size = 12),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 12)
      )
    
    if (is_discrete) {
      p <- p + scale_color_discrete()
    } else {
      p <- p + scale_color_viridis_c()
    }
    
    H_plots[[cn]] <- p
  }
  
  # --- Generate Functional Boxplot ---
  if (is.null(ylim)) {
    ylim <- range(plot_df$H, na.rm = TRUE)
  }
  
  plot_df_wide <- plot_df %>%
    dplyr::select(v, H, ID) %>%
    tidyr::pivot_wider(names_from = v, values_from = H) %>%
    dplyr::select(-ID)
  
  plot_df_wide <- plot_df_wide[rowSums(is.na(plot_df_wide)) == 0, , drop = FALSE]
  
  covbplot_result <- fda::fbplot(
    fit = t(plot_df_wide),
    x = as.numeric(colnames(plot_df_wide)),
    xlim = xlim,
    ylim = ylim,
    xlab = xlab,
    ylab = ylab,
    prob = prob,
    color = color,
    main = if (plot) "Covariate-Adjusted Boxplot" else "",
    plot = plot
  )
  
  # --- Return Results ---
  return(invisible(list(
    H_plots = H_plots,
    H_matrix = plot_df_wide,
    covbplot_result = covbplot_result
  )))
}