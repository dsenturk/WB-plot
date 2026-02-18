wbplot <- function(target,                                     # A d-by-nx data matrix where nx is the number of target densities,
                                                               # and d is the number of points at which the densities are evaluated.
                   type = c("within", "cross"),                # Type of Wasserstein boxplot: "within" for within-sample or "cross" for cross-sample.
                                                               # Default is "within".
                   ref,                                        # A d-by-ny data matrix where ny is the number of reference densities,
                                                               # Required only when type = "cross". For type = "within", defaults to NULL.
                   x_coord,                                    # A vector of length d providing the coordinates at which the densities are evaluated.
                   plot = TRUE,                                # A logical value indicating whether to plot the Wasserstein boxplot. Defaults to TRUE.
                   prob = c(0.75, 0.5, 0.25),                  # A vector providing probabilities for defining central envelopes in decreasing order. 
                   considerskewness = FALSE,                   # A logical value indicating whether to consider skewness in the calculation of the outlier threshold.
                   color = c("#D1F0A0", "#20BFD0", "#007799"), # A vector giving the colors of central regions from light to dark.
                   outliercol = 2,                             # Color for the outlier curves. Defaults to be red.
                   barcol = 4,                                 # Color of bars in a functional boxplot. Defaults to be blue.
                   xlim = NULL,                                # X-axis limits for the plot. 
                   ylim = c(min(target), max(target)),         # Y-axis limits for the plot. 
                   tolerance = 5e-3,                           # Tolerance for checking if densities integrate to 1.
                   ...) {
  
  #############################################################################
  ## Description: Function for producing the within-sample or cross-sample
  ##              Wasserstein boxplots of the given target densities
  ##              (with respect to the reference densities if cross-sample is selected). 
  ##              The function also allows users to obtain the center-outward ranks 
  ##              and raw centrality scores based on the optimal transport theory.
  ## Args:        (see above)
  ## Returns:     A plot of within-sample or cross-sample Wasserstein boxplot
  ##              for the given target densities based on user's choice
  ##              and a list containing the following elements:
  ##              - trans_rank: A vector of transport ranks for the densities.
  ##              - c_scores: A vector of centrality scores for the densities.
  ##              - outpoint: A vector of indices of the outlying curves.
  ##              - medcurve: Index of the median curve.
  #############################################################################
  
  # --- Setup: Packages and Helper Functions ---
  packages <- c("transport", "robustbase")
  new_packages <- packages[!(packages %in% installed.packages()[, "Package"])]
  if (length(new_packages)) {
    install.packages(new_packages)
  }
  lapply(packages, library, character.only = TRUE)
  
  target <- as.matrix(target)
  
  # Install ODP from GitHub if not installed
  if (!("ODP" %in% installed.packages()[,"Package"])) {
    if (!requireNamespace("devtools", quietly = TRUE)) {
      install.packages("devtools")
    }
    devtools::install_github("yqgchen/ODP")
  }
  
  logit <- function(x) { log(x / (1 - x)) }
  dist_wass <- function(x, y) { wasserstein1d(x_coord, x_coord, wa = x, wb = y) }
  
  d <- dim(target)[1]
  nx <- dim(target)[2]
  type <- match.arg(type)
  
  # --- Input Validation ---
  stopifnot(is.matrix(target))
  
  validate_densities <- function(mat, coords, tol, mat_name) {
    # 1. Check for non-negativity
    if (any(mat < 0)) {
      stop(paste0("'", mat_name, "' contains negative values and cannot be a density matrix."), call. = FALSE)
    }
    
    # 2. Check that each column integrates to 1 using the trapezoidal rule
    integrals <- vapply(seq_len(ncol(mat)), function(i) {
      y <- mat[, i]
      # Ensure data is sorted by coordinate for correct integration
      idx <- order(coords)
      x_sorted <- coords[idx]
      y_sorted <- y[idx]
      # Trapezoidal rule: sum of (width * average height) for each interval
      sum(diff(x_sorted) * (y_sorted[-1] + y_sorted[-length(y_sorted)]) / 2)
    }, numeric(1))
    
    failed_indices <- which(abs(integrals - 1) > tol)
    
    if (length(failed_indices) > 0) {
      print(integrals)
      stop(paste0(
        "The input matrix '", mat_name, "' must be a density matrix over 'x_coord' ", 
        "The following columns of '", mat_name, "' do not integrate to 1 (tolerance = ", tol, "):\n",
        paste(failed_indices, collapse = ", ")
      ), call. = FALSE)
    }
    return(invisible(NULL))
  }
  
  # Validate the target matrix
  validate_densities(mat = target, coords = x_coord, tol = tolerance, mat_name = "target")
  
  if (!is.numeric(x_coord) || length(x_coord) != d) {
    stop("x_coord must be numeric of length nrow(target) (== grid size).")
  }
  if (type == "cross") {
    if (is.null(ref)) stop("For cross-sample Wasserstein boxplot, 'ref' must be provided.")
    stopifnot(is.matrix(ref))
    # Validate the ref matrix 
    validate_densities(mat = ref, coords = x_coord, tol = tolerance, mat_name = "ref")
  }
  
  # --- Compute Transport Ranks ---
  # For within-sample, ranks are computed directly from target densities.
  if (type == "within") {
    # No reference needed for within-sample.
    ref <- NULL  
    trans_rank <- GetTpRank(data = t(target), distfun = dist_wass)$rank
  } else if (type == "cross") {
    # For cross-sample, compare each target density against all reference densities.
    ny <- dim(ref)[2]
    dist_mat <- matrix(0, nrow = nx, ncol = ny)
    for (i in 1:nx) {
      dist_mat[i, ] <- sapply(1:ny, function(j) dist_wass(target[, i], ref[, j]))
    }
    
    # Compute empirical quantile functions for the cross-sample distance profiles.
    q_Sup <- seq(0, 1, length.out = 101)
    qf <- list(
      x = q_Sup,
      ymat = t(sapply(1:nx, function(i) {
        GetEQF(x = dist_mat[i, ], qSup = q_Sup, returnSup = FALSE)
      }))
    )
    trans_rank <- GetTpRankFromDistPrfl(qDistPrfl = qf, n = nx, fun = expit)
  }
  
  # --- Identify Median and Centrality Scores ---
  index <- order(trans_rank, decreasing = TRUE)
  med <- trans_rank == max(trans_rank)
  medavg <- matrix(target[, med, drop = FALSE], ncol = sum(med), nrow = d)
  y <- apply(medavg, 1, mean)
  
  # Calculate centrality scores and determine IQR
  c_scores <- logit(trans_rank)
  cutoff_50 <- quantile(c_scores, probs = 0.5)
  top_50 <- c_scores[c_scores >= cutoff_50]
  IQR <- max(top_50) - cutoff_50
  
  # --- Outlier Detection ---
  # Give an option for considering skewness in the outlier threshold.
  medcouple <- mc(c_scores)
  if (considerskewness) {
    fence <- 3 * exp(-medcouple) * IQR
  } else {
    fence <- 3 * IQR
  }
  
  # Define the non-outlying range
  within_range <- c_scores[abs(c_scores - cutoff_50) <= fence]
  q <- length(within_range)
  normal_range <- target[, index[1:q], drop = FALSE]
  maxcurve <- apply(normal_range, 1, max)
  mincurve <- apply(normal_range, 1, min)
  
  # Identify outlying curves and their indices
  if (q < nx) {
    out <- target[, index[(q + 1):nx], drop = FALSE]
    outpoint <- index[(q + 1):nx]
    outly <- 1
  } else {
    out <- NULL
    outpoint <- NULL
    outly <- 0
  }
  
  # --- Plotting ---
  if (plot) {
    # Initialize the plot with the median curve
    plot(x_coord, y, lty = 1, lwd = 2, col = 1, type = 'l', xlim = xlim, ylim = ylim, ...)
    
    # Plot central envelopes
    for (pp in 1:length(prob)) {
      m <- ceiling(nx * prob[pp])
      center <- target[, index[1:m], drop = FALSE]
      inf <- apply(center, 1, min)
      sup <- apply(center, 1, max)
      xx <- c(x_coord, rev(x_coord))
      yy <- c(inf, rev(sup))
      
      if (prob[pp] == 0.5) {
        barval <- (x_coord[1] + x_coord[d]) / 2
        bar_idx <- which.min(abs(x_coord - barval))
        # Plot the whiskers
        lines(c(x_coord[bar_idx], x_coord[bar_idx]), c(maxcurve[bar_idx], sup[bar_idx]), col = barcol, lwd = 2)
        lines(c(x_coord[bar_idx], x_coord[bar_idx]), c(mincurve[bar_idx], inf[bar_idx]), col = barcol, lwd = 2)
        # Plot the 50% central envelope
        polygon(xx, yy, col = color[pp], border = barcol, lwd = 2)
      } else {
        # Plot the other central envelopes
        polygon(xx, yy, col = color[pp], border = NA)
      }
    }
    
    # Plot the median and borders of typical range
    lines(x_coord, target[, index[1]], lty = 1, lwd = 2, col = 1, type = 'l')
    lines(x_coord, maxcurve, col = barcol, lwd = 2)
    lines(x_coord, mincurve, col = barcol, lwd = 2)
    
    # Plot the outlying curves
    if (outly == 1) {
      matlines(x_coord, out, lty = 2, col = outliercol, type = 'l', ...)
    }
  }
  
  # --- Return Results ---
  return(list(
    trans_rank = trans_rank,
    c_scores = c_scores,
    outpoint = sort(outpoint),
    medcurve = which(med)
  ))
}