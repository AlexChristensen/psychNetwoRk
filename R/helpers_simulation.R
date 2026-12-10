#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Shared Simulation Helpers ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

#' @noRd
# Bounds for Weibull distribution
# Returns `TRUE` for each shape and scale pair outside of the bounds
# Updated 04.12.2026
check_bounds <- function(shape, scale)
{
  # The bounds were derived from the 194 empirical datasets
  # from Huth et al. (2025), representing most "standard"
  # conditions that occur in empirical data (round up and down)
  # These ranges will be updated as more empirical data
  # are aggregated
  (shape < 0.70) | (shape > 1.70) | (scale < 0.03) | (scale > 0.19)
}

#' @noRd
# Bootstrapped Weibull parameters within the empirical bounds
# The predicted parameters plus each empirical residual pair; only pairs
# within the empirical bounds are kept (sampling from these is the same as
# rejection sampling of bootstrapped parameters, without the risk of an
# infinite loop when no residual brings the parameters within bounds)
# When no pair is within the bounds, a warning is sent (if `warn = TRUE`)
# and all bootstrapped parameters are returned instead
# Updated 10.12.2026
feasible_weibull <- function(nodes, snr, warn = TRUE)
{

  # Get Weibull model
  weibull_weights <- get(data("weibull_weights", package = "psychNetwoRk", envir = environment()))

  # Predicted parameters
  # (the warning for `nodes` outside of the empirical range is only sent when `warn = TRUE`)
  predicted <- if(warn){
    weibull_parameters(nodes = nodes, snr = snr, bootstrap = FALSE)
  }else{
    suppressWarnings(weibull_parameters(nodes = nodes, snr = snr, bootstrap = FALSE))
  }

  # Bootstrapped parameters
  shape <- predicted[["shape"]] + weibull_weights$shape$residuals
  scale <- predicted[["scale"]] + weibull_weights$scale$residuals

  # Keep parameters within bounds
  keep <- !check_bounds(shape, scale)

  # Warn and fall back to all bootstrapped parameters if none are within bounds
  if(!any(keep)){

    if(warn){
      warning(
        paste0(
          "The edge weight distribution predicted for ", nodes, " nodes and a ",
          "signal-to-noise ratio of ", round(snr, 2), " is outside of the bounds of ",
          "the empirical data (Weibull shape between 0.70 and 1.70 and scale between ",
          "0.03 and 0.19). Edge weights will be generated from parameters outside ",
          "of these bounds. Use a signal-to-noise ratio closer to the empirical ",
          "range (0.64-1.72)"
        ), call. = FALSE
      )
    }

    keep <- rep(TRUE, length(shape))

  }

  # Return feasible parameters
  return(cbind(shape = unname(shape[keep]), scale = unname(scale[keep])))

}

#' @noRd
# Generate from Weibull distribution
# Updated 08.03.2026
weibull_xoshiro <- function(n, shape, scale)
{
  return(scale * (-log(runif_xoshiro(n)))^(1 / shape))
}

#' @noRd
# Generate edge values
# Updated 10.12.2026
generate_edges <- function(nonzero, p, snr, blocks, max_attempts = 1000)
{

  # Calculate possible edges
  possible_edges <- p * (p - 1) / 2

  # Weibull parameters within the empirical bounds
  # (warning is sent once by `check_simulation_inputs`)
  feasible <- feasible_weibull(p, snr, warn = FALSE)

  # Set blocks flag
  blocks_flag <- blocks == 1

  # Generate until no edges are greater than the maximum weight
  for(attempt in seq_len(max_attempts)){

    # Draw Weibull parameters
    params <- feasible[shuffle(seq_len(nrow(feasible)), 1),]

    # Generate edge weights
    if(blocks_flag){ # Unidimensional: partial correlations implied by a one-factor model
      # Mean zero-order correlation (positive manifold), drawn once per network
      rbar <- runif_xoshiro(1, min = 0.25, max = 0.49)
      # Mean partial correlation implied by a unidimensional factor model
      # (van Bork et al., 2018; Waldorp & Marsman, 2021), which shrinks with
      # the number of nodes such that node strength (p - 1) * pbar < 1
      pbar <- rbar / (1 + (p - 2) * rbar)
      # Dispersion of the log weights does not depend on the number of nodes
      # (5th and 95th quantiles of log-normal fits to unidimensional networks)
      sdlog <- runif_xoshiro(1, min = 0.106, max = 0.277)
      # Log-normal centered so that the expected weight is `pbar`
      weights <- exp(log(pbar) - sdlog^2 / 2 + rnorm_ziggurat(possible_edges) * sdlog)
    }else{ # Multidimensional or small-world
      weights <- weibull_xoshiro(
        possible_edges, shape = params[["shape"]], scale = params[["scale"]]
      )
    }

    # Check for weights greater than the maximum weight
    # (no weights greater than max weight = 0.8452469)
    if(!any(weights >= 0.85)){
      break
    }

    # Check for maximum attempts
    if(attempt == max_attempts){
      stop("Could not generate edge weights below the maximum weight", call. = FALSE)
    }

  }

  # Create weighted sampling of weights
  # The Weibull parameters describe ALL possible edges (the full partial
  # correlation matrix), whereas regularized estimators retain a size-biased
  # subset of them. Edges are retained with probability proportional to
  # `weight^3`, so the retained edges are (by design) not Weibull-distributed
  # with the generating parameters: they have a higher shape and SNR, most
  # strongly in sparse networks. The root (3) was chosen by minimizing the
  # Wasserstein distance between retained edges and the empirical EBICglasso
  # and BGGM edges across the Huth et al. datasets (see `04_weights_weighting.Rmd`
  # in the weibull-regularization project). It is a compromise: EBICglasso
  # fits best at lower roots (~1) and BGGM at higher roots (~4-5); a root of
  # 0 (no selection bias) fits clearly worst
  weighted_weights <- weights^3

  # Set weights
  weights <- sort(
    weighted_shuffle(
      x = weights, size = nonzero, prob = weighted_weights / sum(weighted_weights)
    ), decreasing = TRUE
  )

  # Attach attributes to weights
  attr(weights, "params") <- params

  # Return weights
  return(weights)

}

#' @noRd
# Minimally condition the network ----
# Adds the smallest ridge to the (unit) diagonal of the precision matrix such
# that the correlation matrix is positive definite and its condition number is
# at most `target_condition`. The partial correlations of the conditioned
# network are exactly those of the original divided by the diagonal, so this
# multiplies every edge weight by `shrinkage = 1 / diagonal` (weights are
# shrunk uniformly; no draw is rejected for being poorly conditioned)
# `lambda` is the ridge added to the unit diagonal (`diagonal = 1 + lambda`)
# Updated 04.12.2026
condition_network <- function(network, target_condition)
{

  # Obtain pre-inversion matrix
  Omega <- -network
  diag(Omega) <- 1

  # Smallest diagonal that makes the precision matrix positive definite
  # (no less than the unit diagonal)
  lower <- max(1, 1 - min(matrix_eigenvalues(Omega)) + 1e-05)

  # Difference between the condition number and the target for a diagonal
  condition_gap <- function(diagonal){

    # Create precision
    diag(Omega) <- diagonal

    # Compute the precision matrix
    K <- try(solve(Omega), silent = TRUE)

    # Catch bad matrices
    if(is(K, "try-error")){
      return(1e+10)
    }else{
      return(fast_kappa(cov2cor(K)) - target_condition)
    }

  }

  # Check for already at the target
  if(condition_gap(lower) <= 0){
    diagonal <- lower
  }else{

    # Expand the upper bound until the target is reached
    upper <- lower + 0.30
    while(condition_gap(upper) > 0 && upper < 1e+06){
      upper <- lower + 2 * (upper - lower)
    }

    # Find the smallest diagonal that reaches the target
    diagonal <- uniroot(condition_gap, interval = c(lower, upper), tol = 1e-10)$root

  }

  # Set diagonal on precision
  diag(Omega) <- diagonal

  # Return results
  return(
    list(
      R = cov2cor(solve(Omega)), lambda = diagonal - 1, shrinkage = 1 / diagonal
    )
  )

}

#' @noRd
# Population correlations, conditioning, and validity checks ----
# Shared by `simulate_sbm` and `simulate_smallworld`: obtains the population
# correlation matrix of the network; when it is not positive definite or its
# condition number exceeds `target_condition`, the network is minimally
# conditioned (ridge; all edge weights are shrunk by the same factor). The
# condition number (with a slack of 1 over `target_condition`) and the maximum
# correlation are checked
# The Weibull parameters describe the distribution of all possible edges
# (before selection and conditioning), so they are not re-estimated or
# re-checked against the empirical bounds from the retained edges
# Updated 04.12.2026
condition_and_validate <- function(
    network, params, target_condition, max_correlation, lower_triangle
)
{

  # Get population values
  R <- silent_call(pcor2cor(network))

  # Set lambda and shrinkage (no shrinkage unless conditioned)
  lambda <- NA
  shrinkage <- 1

  # Eigenvalues (positive definiteness and condition number)
  eigenvalues <- swiftelse(anyNA(R), NA, matrix_eigenvalues(R))

  # Check for positive definite and condition number
  if(
    anyNA(eigenvalues) || any(eigenvalues <= .Machine$double.eps) ||
    (max(abs(eigenvalues)) / min(abs(eigenvalues))) > target_condition
  ){

    # Try to condition network
    output <- try(condition_network(network, target_condition), silent = TRUE)

    # Check for whether correlation matrix is conditioned
    if(is(output, "try-error")){
      stop("Ill-conditioned", call. = FALSE)
    }

    # Store outputs
    lambda <- output$lambda
    shrinkage <- output$shrinkage

    # Update network and correlations
    P <- cor2pcor(output$R)
    P[network == 0] <- 0
    dimnames(P) <- dimnames(network)
    network <- P
    R <- silent_call(pcor2cor(network))

    # Check for positive definite again
    eigenvalues <- swiftelse(anyNA(R), NA, matrix_eigenvalues(R))
    if(anyNA(eigenvalues) || any(eigenvalues <= .Machine$double.eps)){
      stop("Not positive definite", call. = FALSE)
    }

  }

  # Check for condition
  condition <- max(abs(eigenvalues)) / min(abs(eigenvalues))
  if(condition > (target_condition + 1)){
    stop("Condition number exceeds target", call. = FALSE)
  }

  # Check for maximum correlation
  if(max(abs(R[lower_triangle])) > max_correlation){
    stop("Max correlation exceeds target", call. = FALSE)
  }

  # Add names
  dimnames(R) <- dimnames(network)

  # Return results
  return(
    list(
      R = R, network = network, params = params,
      lambda = lambda, shrinkage = shrinkage, condition = condition
    )
  )

}

#' @noRd
# Repeated attempts with rejections ----
# `attempt()` returns a result or signals an error whose message is the
# rejection reason; stops after `max_iterations` with a table of reasons
# Updated 20.11.2026
simulation_loop <- function(attempt, max_iterations, structure)
{

  # Collect rejections
  rejections <- character(length = max_iterations)

  # Loop through attempts
  for(iteration in seq_len(max_iterations)){

    # Attempt
    output <- tryCatch(
      attempt(),
      error = function(e){structure(conditionMessage(e), class = "rejection")}
    )

    # Check for rejection
    if(is(output, "rejection")){
      rejections[iteration] <- unclass(output)
      next
    }

    # Return result
    return(list(output = output, iterations = iteration, rejections = rejections))

  }

  # Collect rejections
  rejection_table <- fast_table(rejections)
  rejection_table <- rejection_table[names(rejection_table) != ""]

  # Return error
  stop(
    paste0(
      "Reached maximum iterations: Could not find weights that converge for the ",
      structure, " structure. Resulting rejections were due to:\n\n",
      paste0(names(rejection_table), " = ", rejection_table, collapse = "\n")
    ), call. = FALSE
  )

}

#' @noRd
# Default proportion of negative edges ----
# Empirical distribution of the proportion of negative edges among the
# SELECTED (nonzero) edges of the EBICglasso and BGGM networks across the 194
# psychometric networks (pooled over both estimators; mean = 0.19, SD = 0.14,
# range = 0 to 0.60), clamped to 0 and `maximum`. The proportion among ALL
# edges of the sample partial correlation matrices (mean = 0.34, SD = 0.087)
# is not used because it includes the edges that are not selected, which are
# negative about as often as they are positive. The simulators apply the
# proportion to the retained (nonzero) edges
# Updated 03.12.2026
default_negative_proportion <- function(maximum)
{
  return(min(max(0.19 + rnorm_ziggurat(1) * 0.14, 0), maximum))
}

#' @noRd
# Default sign balance ----
# `sign_balance` is the probability that an edge keeps the sign from the node
# flips (1 = structurally balanced network, 0 = independent signs). It is
# sampled from the empirical distribution of the excess of balanced triangles
# over the number expected from independent signs among the selected edges of
# the EBICglasso (n = 105; mean excess = 0.64) and BGGM (n = 77; mean excess =
# 0.05) networks (at least 30 triangles and 5% to 50% negative edges), pooled
# over both estimators. The excess is mapped to `sign_balance` by the simulated
# relationship `excess = sign_balance^2.4`. The distribution is wide and
# bimodal because the estimators disagree (and includes sampling error in the
# empirical networks). Quantiles of `sign_balance` at 0, 0.05, ..., 1 are
# linearly interpolated
# Updated 03.12.2026
default_sign_balance <- function()
{
  return(
    approx(
      x = seq(0, 1, 0.05),
      y = c(
        0, 0, 0, 0, 0.242, 0.366, 0.426, 0.471, 0.534, 0.609, 0.653,
        0.712, 0.771, 0.811, 0.869, 0.911, 0.934, 0.966, 0.983, 1, 1
      ), xout = runif_xoshiro(1)
    )$y
  )
}

#' @noRd
# Input checks shared by `simulate_sbm` and `simulate_smallworld` ----
# Updated 10.12.2026
check_simulation_inputs <- function(
    nodes, snr, negative_proportion, maximum_negative, sample_size,
    skew, skew_range, target_condition, max_correlation, max_iterations,
    function_name, weibull = TRUE
)
{

  # Error for 'snr'
  typeof_error(snr, "numeric", function_name)
  length_error(snr, 1, function_name)
  range_error(snr, c(0.01, Inf), function_name)

  # Send warning if beyond bounds
  # (only when edge weights come from the Weibull model)
  if(weibull && ((snr < 0.64) | (snr > 1.72))){
    warning(
      paste0(
        "The signal-to-noise ratio specified (", round(snr, 2), ") is beyond ",
        "the bounds of cataloged empirical data (0.64-1.72). "
      ), call. = FALSE
    )
  }

  # Warn if Weibull parameters within the empirical bounds cannot be generated
  if(weibull){
    invisible(feasible_weibull(nodes, snr, warn = TRUE))
  }

  # Errors for 'negative_proportion'
  typeof_error(negative_proportion, "numeric", function_name)
  length_error(negative_proportion, 1, function_name)
  range_error(negative_proportion, c(0, maximum_negative), function_name)

  # Errors for 'sample_size'
  typeof_error(sample_size, "numeric", function_name)
  length_error(sample_size, 1, function_name)
  range_error(sample_size, c(1, Inf), function_name)

  # Errors for 'skew'
  typeof_error(skew, "numeric", function_name)
  length_error(skew, c(1, nodes), function_name)
  range_error(skew, c(-2, 2), function_name)

  # Errors for 'skew_range'
  if(!is.null(skew_range)){
    typeof_error(skew_range, "numeric", function_name)
    length_error(skew_range, 2, function_name)
    range_error(skew_range, c(-2, 2), function_name)
  }

  # Errors for 'target_condition'
  typeof_error(target_condition, "numeric", function_name)
  length_error(target_condition, 1, function_name)
  range_error(target_condition, c(1, 100), function_name)

  # Errors for 'max_correlation'
  typeof_error(max_correlation, "numeric", function_name)
  length_error(max_correlation, 1, function_name)
  range_error(max_correlation, c(0, 1), function_name)

  # Errors for 'max_iterations'
  typeof_error(max_iterations, "numeric", function_name)
  length_error(max_iterations, 1, function_name)
  range_error(max_iterations, c(1, Inf), function_name)

}

#' @noRd
# Check for whole numbers ----
# Updated 20.11.2026
whole_number_error <- function(input, function_name)
{
  if(any(input != round(input))){
    stop(
      paste0(
        "Input into '", deparse(substitute(input)), "' must be whole numbers",
        " (in `", function_name, "`)"
      ), call. = FALSE
    )
  }
}

#' @noRd
# Simulate data
# Skew values are rounded to the nearest 0.05; with `skew_range`, one skew
# per variable is drawn from the values in the range (in increments of 0.05)
# Updated 20.11.2026
simulate_data <- function(n, p, R, skew, skew_range)
{

  # Set skew
  if(!is.null(skew_range)){

    # Possible skews in the range (increments of 0.05)
    possible_skews <- round(
      seq(round(min(skew_range) * 20) / 20, round(max(skew_range) * 20) / 20, by = 0.05), 2
    )

    # Draw one skew per variable
    skew <- shuffle_replace(possible_skews, p)

  }else{

    # Round to the nearest 0.05
    skew <- round(round(skew * 20) / 20, 2)

    # One skew per variable
    if(length(skew) == 1){
      skew <- rep(skew, p)
    }

  }

  # Generate data
  data <- matrix(rnorm_ziggurat(n * p), nrow = n, ncol = p) %*% chol(R)

  # Loop through columns
  for(i in seq_len(p)){
    data[,i] <- skew_continuous(skew = skew[i], data = data[,i])
  }

  # Add column names to data
  names(skew) <- colnames(data) <- node_names(p)

  # Return data and skew
  return(list(data = data, skew = skew))

}
