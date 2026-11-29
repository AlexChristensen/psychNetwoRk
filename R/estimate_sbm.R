#' Estimates a Stochastic Block Model
#'
#' @description
#' Partitions the nodes of a weighted network into a known number of blocks by
#' maximizing the likelihood of a two-part planted-partition block model: one
#' part for whether an edge exists and one for its weight. The model is fitted
#' by classification (hard-assignment) Expectation-Maximization (EM) with many
#' random starts followed by a local search.
#'
#' @param network Matrix.
#' A square, numeric matrix representing a weighted network (e.g., partial
#' correlations). Only the size of the weights is used: the matrix is made
#' symmetric by averaging it with its transpose, absolute values are taken, and
#' the diagonal is set to zero.
#'
#' @param blocks Numeric (length = 1).
#' Number of blocks. Must be between 1 and the number of nodes. Every block
#' has at least one node.
#'
#' @param nstart Numeric (length = 1).
#' Number of random starts. Defaults to \code{100}.
#'
#' @param ils_iterations Numeric (length = 1).
#' Number of local search iterations on the best solution across the random
#' starts. Use \code{0} to skip the local search. Defaults to \code{50}.
#'
#' @param perturb_size Numeric (length = 1).
#' Number of nodes given a random block in each local search iteration (limited
#' to the number of nodes). Defaults to \code{4}.
#'
#' @param tolerance Numeric (length = 1).
#' Weights with an absolute value less than or equal to \code{tolerance} are
#' treated as absent edges. Defaults to \code{1e-08}.
#'
#' @param max_sweeps Numeric (length = 1).
#' Maximum number of sweeps over the nodes in each EM run. Defaults to
#' \code{100}.
#'
#' @param seed Numeric (length = 1).
#' Seed for reproducible results. Defaults to \code{NULL} (random results).
#' A seeded call does not change the R session's random number stream.
#'
#' @details
#' \strong{Model.} Each node \eqn{i} belongs to a block \eqn{z_i}, with block
#' proportions \eqn{\pi}. For each pair of nodes, let \eqn{s} be "within" if
#' \eqn{z_i = z_j} and "between" otherwise. An edge exists with probability
#' \eqn{p_s}, and the absolute weight of an existing edge follows a Weibull
#' distribution with shape and scale parameters specific to \eqn{s}.
#'
#' \strong{Objective.} The complete-data log-likelihood
#'
#' \deqn{\sum_{i < j} \left[E_{ij} \left(\log p_s + \log f_s(w_{ij})\right) +
#' (1 - E_{ij}) \log (1 - p_s)\right] + \sum_i \log \pi_{z_i}}
#'
#' is maximized over both the block labels and the parameters, where
#' \eqn{E_{ij}} indicates an edge and \eqn{f_s} is the Weibull density.
#'
#' \strong{Estimation.} Each sweep of a run estimates the parameters from the
#' current labels by maximum likelihood and then visits every node once, in
#' random order, moving it to the block with the highest log-likelihood given
#' all other labels. A node moves only if the log-likelihood increases by more
#' than 1e-10, and never out of a block that would be left empty. A run ends
#' after a sweep without moves or after \code{max_sweeps} sweeps. Runs start
#' from random labels with blocks of nearly equal size. Each local search
#' iteration then gives \code{perturb_size} nodes of the best solution a random
#' block, runs the EM again, and keeps the result if its log-likelihood is
#' higher.
#'
#' The Weibull shape is limited to the range 0.05 to 20. When a class of edges
#' (within or between) has fewer than three edges, or only identical weights,
#' an exponential distribution (shape of 1) with the mean weight is used (a
#' scale of 0.1 if the class has no edges). Edge probabilities are kept between
#' 1e-06 and 1 - 1e-06.
#'
#' The likelihood has many local maxima, so the result is the best solution
#' found and is not guaranteed to be the global maximum. The proportion of
#' random starts reaching the best log-likelihood (see \code{start_logliks})
#' indicates how hard the solution was to find; increase \code{nstart} when few
#' starts reach it. The estimation is written in C and runs on a single thread.
#'
#' @return Returns a list of class \code{"pn_sbm"} containing:
#'
#' \item{membership}{Estimated block of each node (named). Block numbers are
#' arbitrary}
#'
#' \item{loglik}{Complete-data log-likelihood of \code{membership}}
#'
#' \item{start_logliks}{Log-likelihood reached by each random start}
#'
#' \item{edge_probability}{Estimated probability of an edge \code{within} and
#' \code{between} blocks}
#'
#' \item{weibull}{Matrix of estimated Weibull \code{shape} and \code{scale}
#' parameters of the edge weights \code{within} and \code{between} blocks}
#'
#' @examples
#' # Construct density matrix for 3 blocks
#' dm <- matrix(0.20, nrow = 3, ncol = 3)
#' diag(dm) <- 0.90
#'
#' # Simulate a network with 3 blocks
#' simulated <- simulate_sbm(
#'   nodes = 6, blocks = 3, density_matrix = dm,
#'   sample_size = 500, seed = 42
#' )
#'
#' # Estimate the block model of the population network
#' estimate <- estimate_sbm(
#'   network = simulated$parameters$network,
#'   blocks = 3, seed = 42
#' )
#'
#' # Detailed results
#' summary(estimate)
#'
#' # Compare estimated and true membership
#' table(estimate$membership, simulated$parameters$membership)
#'
#' @author Alexander P. Christensen <alexpaulchristensen@gmail.com>
#'
#' @export
#'
# Estimate stochastic block model ----
# Updated 28.11.2026
estimate_sbm <- function(
    network, blocks, nstart = 100, ils_iterations = 50, perturb_size = 4,
    tolerance = 1e-08, max_sweeps = 100, seed = NULL
)
{

  # Set seed (reproducible results)
  seed_token <- seed_start(seed)
  on.exit(seed_end(seed_token), add = TRUE)

  # Check for input errors
  ## Returns network as a matrix
  network <- estimate_sbm_errors(
    network, blocks, nstart, ils_iterations,
    perturb_size, tolerance, max_sweeps
  )

  # Use edge weight size only: symmetric, absolute values, and no self-loops
  network <- abs((network + t(network)) / 2)
  diag(network) <- 0
  storage.mode(network) <- "double"

  # Estimate model
  result <- .Call(
    "r_estimate_sbm",
    network, as.integer(blocks), as.integer(nstart),
    as.integer(ils_iterations), as.integer(perturb_size),
    as.numeric(tolerance), as.integer(max_sweeps), call_seed(NULL),
    PACKAGE = "psychNetwoRk"
  )

  # Name results
  names(result$membership) <- swiftelse(
    is.null(colnames(network)), node_names(ncol(network)), colnames(network)
  )
  names(result$edge_probability) <- c("within", "between")
  dimnames(result$weibull) <- list(c("within", "between"), c("shape", "scale"))

  # Add class
  class(result) <- "pn_sbm"

  # Return results
  return(result)

}

# Errors ----
# Updated 28.11.2026
#' @noRd
estimate_sbm_errors <- function(
    network, blocks, nstart, ils_iterations,
    perturb_size, tolerance, max_sweeps
)
{

  # Object error for 'network'
  object_error(network, c("matrix", "data.frame", "tibble"), "estimate_sbm")

  # Check for matrix
  if(get_object_type(network) != "matrix"){
    network <- as.matrix(as.data.frame(network))
  }

  # Errors for 'network'
  typeof_error(network, "numeric", "estimate_sbm")
  if(nrow(network) != ncol(network) || ncol(network) < 2){
    stop("`estimate_sbm` requires a square 'network' with at least two nodes.", call. = FALSE)
  }
  if(!all(is.finite(network))){
    stop("`estimate_sbm` requires finite values in 'network' (no NA, NaN, or Inf).", call. = FALSE)
  }

  # Errors for 'blocks'
  typeof_error(blocks, "numeric", "estimate_sbm")
  length_error(blocks, 1, "estimate_sbm")
  range_error(blocks, c(1, ncol(network)), "estimate_sbm")
  whole_number_error(blocks, "estimate_sbm")

  # Errors for 'nstart'
  typeof_error(nstart, "numeric", "estimate_sbm")
  length_error(nstart, 1, "estimate_sbm")
  range_error(nstart, c(1, .Machine$integer.max), "estimate_sbm")
  whole_number_error(nstart, "estimate_sbm")

  # Errors for 'ils_iterations'
  typeof_error(ils_iterations, "numeric", "estimate_sbm")
  length_error(ils_iterations, 1, "estimate_sbm")
  range_error(ils_iterations, c(0, .Machine$integer.max), "estimate_sbm")
  whole_number_error(ils_iterations, "estimate_sbm")

  # Errors for 'perturb_size'
  typeof_error(perturb_size, "numeric", "estimate_sbm")
  length_error(perturb_size, 1, "estimate_sbm")
  range_error(perturb_size, c(1, .Machine$integer.max), "estimate_sbm")
  whole_number_error(perturb_size, "estimate_sbm")

  # Errors for 'tolerance'
  typeof_error(tolerance, "numeric", "estimate_sbm")
  length_error(tolerance, 1, "estimate_sbm")
  range_error(tolerance, c(0, Inf), "estimate_sbm")

  # Errors for 'max_sweeps'
  typeof_error(max_sweeps, "numeric", "estimate_sbm")
  length_error(max_sweeps, 1, "estimate_sbm")
  range_error(max_sweeps, c(1, .Machine$integer.max), "estimate_sbm")
  whole_number_error(max_sweeps, "estimate_sbm")

  # Return network
  return(network)

}
