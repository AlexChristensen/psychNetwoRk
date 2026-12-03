#' Estimates a Stochastic Block Model
#'
#' @description
#' Partitions the nodes of a weighted network into a known number of blocks
#' with a stochastic block model that has an edge probability for every block
#' and every pair of blocks, so that blocks may differ in size and density.
#' The model has two parts: one for whether an edge exists and one for its
#' weight. It is fitted by classification (hard-assignment)
#' Expectation-Maximization (EM) with many random starts followed by a local
#' search.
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
#' @param assortative Boolean (length = 1).
#' Whether to require an assortative structure: each block is at least as dense
#' as its connections with any other block, and the mean edge weight within
#' blocks is at least the mean edge weight between blocks. Use \code{FALSE} to
#' allow any structure. Defaults to \code{TRUE}.
#'
#' @param nstart Numeric (length = 1).
#' Number of random starts. Defaults to \code{100}.
#'
#' @param ils_iterations Numeric (length = 1).
#' Number of local search iterations on the best solution across the random
#' starts. Use \code{0} to skip the local search. Defaults to \code{500}.
#'
#' @param perturb_size Numeric (length = 1).
#' Number of nodes moved to a different block in the local search iterations
#' that move single nodes (limited to the number of nodes). Defaults to
#' \code{4}.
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
#' @param tau Numeric (length = 1).
#' Precision (inverse variance) of a normal prior that pulls the edge
#' probability of every pair of blocks toward the edge density of its class:
#' pairs of the same block toward the density within blocks, and pairs of
#' different blocks toward the density between blocks. Larger values shrink more
#' (a very large value gives every class a single probability) and \code{0}
#' turns the prior off. Must be finite. The default of \code{300} is a standard deviation of
#' about 0.058. Defaults to \code{300}.
#'
#' @details
#' \strong{Model.} Each node \eqn{i} belongs to a block \eqn{z_i}, and every
#' block is equally likely (the block sizes are not estimated, so blocks of
#' equal and unequal sizes are favored equally). An edge between nodes
#' \eqn{i} and \eqn{j} exists with
#' probability \eqn{P_{z_i z_j}}, where \eqn{P} is a symmetric
#' \code{blocks x blocks} matrix. The absolute weight of an existing edge
#' follows a normal distribution with a mean and variance for edges within
#' blocks (\eqn{z_i = z_j}) and for edges between blocks.
#'
#' \strong{Objective.} The complete-data log-likelihood
#'
#' \deqn{\sum_{i < j} \left[E_{ij} \left(\log P_{z_i z_j} +
#' \log f_{ij}(w_{ij})\right) + (1 - E_{ij}) \log (1 - P_{z_i z_j})\right] -
#' n \log K}
#'
#' (where \eqn{E_{ij}} indicates an edge, \eqn{f_{ij}} is the normal
#' density within or between blocks, and \eqn{K} is the number of blocks) plus
#' the log of a prior is maximized over both the block labels and the
#' parameters. The prior has two parts. A weak part adds one
#' pseudo-observation to each estimate: one pair of nodes with the overall
#' edge probability to every element of \eqn{P}, and the weights of all edges,
#' with a total weight of one, to both normal distributions. An element of
#' \eqn{P} with \eqn{E} edges among \eqn{N} pairs of nodes is then
#' estimated as \eqn{(E + d) / (N + 1)}, where \eqn{d} is the overall edge
#' probability (kept between 1e-06 and 1 - 1e-06). Estimates therefore remain
#' defined when a block or class of edges has little or no data. The second
#' part, controlled by \code{tau}, is a normal prior on every element of
#' \eqn{P} with mean at the edge probability of its class (the density within
#' blocks for the diagonal, the density between blocks for the rest, both
#' recomputed from the current blocks) and precision \code{tau}. It stabilizes
#' the estimates of small blocks, which have few pairs of nodes, and each
#' element of \eqn{P} then maximizes
#' \eqn{E \log P + (N - E) \log (1 - P) - \tau (P - c)^2 / 2}.
#'
#' A network without edges, or with edge weights that are all equal (e.g., a
#' binary network), is partitioned using the edges only, and the weight
#' parameters are \code{NA}.
#'
#' \strong{Assortative structure.} With \code{assortative = TRUE}, the
#' parameters are estimated subject to \eqn{P_{rr} \ge P_{rs}} for every
#' \eqn{s \ne r} and to a mean weight within blocks that is not smaller than
#' the mean weight between blocks. Parameters that would break a requirement are set
#' equal at their boundary (equal edge probabilities, or equal mean weights).
#' Many equal values suggest that the network does not have an assortative
#' structure with this number of blocks.
#'
#' \strong{Estimation.} Each sweep of a run estimates the parameters from the
#' current labels and then visits every node once, in random order, moving it
#' to the block with the highest log-likelihood given all other labels. A node
#' moves only if the log-likelihood increases by more than 1e-10, and never out
#' of a block that would be left empty. A run ends after a sweep without moves
#' or after \code{max_sweeps} sweeps. Runs start from random labels,
#' alternating between blocks of nearly equal size and blocks of random size.
#' Each local search iteration then changes the best solution, runs the EM
#' again, and keeps the result if its objective is higher. The changes
#' alternate between moving \code{perturb_size} nodes to other blocks and
#' merging two blocks while splitting a third (with fewer than three blocks,
#' nodes are always moved). There is no local search with one block or with one
#' block per node.
#'
#' The objective has many local maxima, so the result is the best solution
#' found and is not guaranteed to be the global maximum. The proportion of
#' random starts reaching the best objective (see \code{start_objectives})
#' indicates how hard the solution was to find; increase \code{nstart} and
#' \code{ils_iterations} when few starts reach it. Networks with many small
#' blocks or weak structure are the hardest. The estimation is written in C and
#' runs on a single thread.
#'
#' @return Returns a list of class \code{"pn_sbm"} containing:
#'
#' \item{membership}{Estimated block of each node (named). Block numbers are
#' arbitrary}
#'
#' \item{loglik}{Complete-data log-likelihood of \code{membership} at the
#' estimated parameters (without the prior)}
#'
#' \item{objective}{Log-likelihood plus the log of the prior, which is the
#' value that was maximized}
#'
#' \item{start_objectives}{Objective reached by each random start}
#'
#' \item{edge_probability}{Estimated \code{blocks x blocks} matrix of edge
#' probabilities, in the order of the block numbers}
#'
#' \item{weights}{Matrix of the estimated \code{mean} and standard deviation
#' (\code{sd}) of the edge weights \code{within} and \code{between} blocks
#' (in the units of the absolute weights of \code{network})}
#'
#' \item{assortative}{Whether the parameters were required to be assortative}
#'
#' @examples
#' # Construct a density matrix for 3 blocks with different densities
#' dm <- matrix(c(
#'   0.90, 0.30, 0.05,
#'   0.30, 0.70, 0.15,
#'   0.05, 0.15, 0.80
#' ), nrow = 3, ncol = 3)
#'
#' # Simulate a network with 3 blocks of different sizes
#' simulated <- simulate_sbm(
#'   nodes = c(4, 6, 8), blocks = 3, density_matrix = dm,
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
#' # Allow any block structure
#' estimate_sbm(
#'   network = simulated$parameters$network,
#'   blocks = 3, assortative = FALSE, seed = 42
#' )
#'
#' @author Alexander P. Christensen <alexpaulchristensen@gmail.com>
#'
#' @export
#'
# Estimate stochastic block model ----
# Updated 03.12.2026
estimate_sbm <- function(
    network, blocks, assortative = TRUE, nstart = 100,
    ils_iterations = 500, perturb_size = 4, tolerance = 1e-08, max_sweeps = 100,
    seed = NULL, tau = 300
)
{

  # Set seed (reproducible results)
  seed_token <- seed_start(seed)
  on.exit(seed_end(seed_token), add = TRUE)

  # Check for input errors
  ## Returns network as a matrix
  network <- estimate_sbm_errors(
    network, blocks, assortative, nstart, ils_iterations,
    perturb_size, tolerance, max_sweeps, tau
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
    as.numeric(tolerance), as.integer(max_sweeps), assortative, call_seed(NULL),
    as.numeric(tau), PACKAGE = "psychNetwoRk"
  )

  # Name results
  names(result$membership) <- swiftelse(
    is.null(colnames(network)), node_names(ncol(network)), colnames(network)
  )
  dimnames(result$edge_probability) <- list(seq_len(blocks), seq_len(blocks))
  dimnames(result$weights) <- list(c("within", "between"), c("mean", "sd"))

  # Whether the parameters were constrained to be assortative
  result$assortative <- assortative

  # Add class
  class(result) <- "pn_sbm"

  # Return results
  return(result)

}

# Errors ----
# Updated 30.11.2026
#' @noRd
estimate_sbm_errors <- function(
    network, blocks, assortative, nstart, ils_iterations,
    perturb_size, tolerance, max_sweeps, tau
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

  # Errors for 'assortative'
  typeof_error(assortative, "logical", "estimate_sbm")
  length_error(assortative, 1, "estimate_sbm")
  if(is.na(assortative)){
    stop("`estimate_sbm` requires 'assortative' to be TRUE or FALSE.", call. = FALSE)
  }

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

  # Errors for 'tau'
  typeof_error(tau, "numeric", "estimate_sbm")
  length_error(tau, 1, "estimate_sbm")
  if(is.na(tau) || !is.finite(tau) || tau < 0){
    stop("`estimate_sbm` requires 'tau' to be a finite number of at least 0.", call. = FALSE)
  }

  # Return network
  return(network)

}
